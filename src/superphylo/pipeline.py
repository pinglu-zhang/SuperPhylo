# SPDX-License-Identifier: GPL-3.0-or-later
"""Run SuperPhylo from unaligned FASTA or an ordered collection of alignments."""

from __future__ import annotations

import csv
import os
import shutil
import tempfile
import threading
from dataclasses import asdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from .analysis.diagnostics import (export_dual_support_tree, export_itol_annotations,
                                   export_itol_taxonomy_colorstrips, export_nhx_tree,
                                   run_diagnostics, summarize_edges_taxonomy, tsv_has_data_rows)
from .analysis.placement import evaluate_novel_placement_multi_rank
from .analysis.report import generate_markdown_report
from .analysis.taxonomy import (_inspect_taxonomy_columns, evaluate_taxonomy_multi_rank,
                                iter_taxonomy_rows)
from .analysis.topology import build_leaf_hash_map, inspect_tree
from .config import RunConfig, parse_gpu_ids, select_replicates, stratified_replicates
from .consensus import (build_consensus, refit_branch_lengths, restore_duplicate_leaves,
                        restore_leaf_ids, root_tree)
from .msa import msa_spec, run_msa_ensemble
from .qc import _has_unsafe_chars, detect_non_fasta_format, load_seq_stats_tsv, run_input_qc
from .runner import (engine_record, file_record, load_checkpoint, log_progress, log_warning,
                     open_text_stream, read_json, recorded_input, save_checkpoint, stage_input,
                     stage_spec, write_json_atomic)
from .tree import (MSA_EXTENSIONS, build_model_flags, detect_msa_alphabet, msa_stem, run_tree_ensemble,
                   tree_spec, validate_stems)
from .trim import run_msa_trimming, trim_spec


RUN_STAGES = ("qc", "align", "trim", "tree", "supermre", "analyze")


_NON_FASTA_MSA_EXTS = (".phy", ".phylip", ".nex", ".nexus", ".sto", ".stockholm", ".clustal", ".clustalw")


def _resolve_msa_inputs(inputs: List[Path]) -> List[Path]:
    files = []
    extensions = tuple(ext + compression for ext in MSA_EXTENSIONS for compression in ("", ".gz", ".zst"))
    for p in inputs:
        if p.is_dir():
            matches = sorted(x for x in p.iterdir() if x.is_file() and x.name.lower().endswith(extensions))
            if not matches:
                other_alns = sorted(
                    x.name for x in p.iterdir()
                    if x.is_file() and x.name.lower().endswith(_NON_FASTA_MSA_EXTS)
                )
                if other_alns:
                    sample = ", ".join(other_alns[:3])
                    raise FileNotFoundError(
                        f"No FASTA alignment files in {p} (found non-FASTA file(s): {sample}; "
                        "convert PHYLIP/NEXUS/Stockholm alignments to FASTA first)"
                    )
                raise FileNotFoundError(f"No alignment files in {p}")
            files.extend(matches)
        else:
            files.append(p)
    if not files:
        raise ValueError("No MSA inputs supplied")
    files = [p.resolve() for p in files]
    for path in files:
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing or empty MSA file: {path}")
    validate_stems(files)
    return files


def _prepare_msa_inputs(
    inputs: List[Path],
    qc_dir: Path,
    *,
    sanitize_ids: str = "auto",
    zstd_bin=None,
    force: bool = False,
    quiet: bool = False,
) -> Tuple[List[Path], Dict[str, str], Optional[Path]]:
    """Validate MSA FASTA headers and reversibly sanitize Newick-unsafe IDs when needed."""
    ref_ids = None
    ref_path = inputs[0]
    unsafe_any: List[str] = []
    for path in inputs:
        seen = set()
        dup = []
        unsafe = []
        saw_first = False
        with open_text_stream(path, zstd_bin=zstd_bin) as fh:
            for raw_line in fh:
                line = raw_line.lstrip("\ufeff") if not saw_first else raw_line
                s = line.strip()
                if not s:
                    continue
                if not saw_first:
                    saw_first = True
                    if not s.startswith(">"):
                        fmt = detect_non_fasta_format(s)
                        if fmt is not None:
                            raise ValueError(
                                f"Detected {fmt} format in {path.name}; SuperPhylo requires FASTA alignments "
                                "(headers starting with '>'). Please convert to FASTA first."
                            )
                        raise ValueError(f"Sequence data before FASTA header in MSA file: {path}")
                if not s.startswith(">"):
                    continue
                header = s[1:].strip()
                if not header:
                    raise ValueError(f"Empty FASTA header in MSA file: {path}")
                seq_id = header.split()[0]
                if seq_id in seen:
                    dup.append(seq_id)
                seen.add(seq_id)
                if _has_unsafe_chars(seq_id):
                    unsafe.append(seq_id)
        if dup:
            raise ValueError(f"Duplicate sequence IDs in {path.name}: {', '.join(sorted(set(dup))[:5])}")
        if len(seen) < 4:
            raise ValueError(f"At least 4 sequences are required in {path.name}, found {len(seen)}")
        if unsafe:
            unsafe_any.extend(unsafe)
        if ref_ids is None:
            ref_ids = seen
        elif seen != ref_ids:
            missing = sorted(ref_ids - seen)[:5]
            extra = sorted(seen - ref_ids)[:5]
            parts = []
            if missing:
                parts.append(f"missing {', '.join(missing)}")
            if extra:
                parts.append(f"extra {', '.join(extra)}")
            raise ValueError(
                f"MSA sequence ID mismatch between {ref_path.name} ({len(ref_ids)}) and "
                f"{path.name} ({len(seen)}): {'; '.join(parts)}"
            )

    if unsafe_any and sanitize_ids == "never":
        raise ValueError(
            f"Unsafe Newick characters in MSA sequence IDs (e.g. {', '.join(unsafe_any[:3])}). "
            "Use --sanitize-ids auto or always."
        )

    need_sanitize = sanitize_ids == "always" or (sanitize_ids == "auto" and bool(unsafe_any))
    if not need_sanitize:
        return inputs, {}, None

    assert ref_ids is not None
    ordered_orig = sorted(ref_ids)
    orig_to_clean = {orig: f"SP{idx:07d}" for idx, orig in enumerate(ordered_orig, start=1)}
    clean_to_orig = {clean: orig for orig, clean in orig_to_clean.items()}

    qc_dir.mkdir(parents=True, exist_ok=True)
    clean_dir = qc_dir / "msa_clean"
    clean_dir.mkdir(parents=True, exist_ok=True)
    id_map_tsv = qc_dir / "id_map.tsv"
    clean_paths = [clean_dir / f"{msa_stem(p)}.afa" for p in inputs]

    done = qc_dir / "msa_sanitize.done.json"
    spec = stage_spec("msa_sanitize", [file_record(p) for p in inputs], engine_record(None),
                      sanitize_ids=sanitize_ids, n_ids=len(ordered_orig))
    if not force and load_checkpoint(done, spec, [id_map_tsv, *clean_paths]):
        return clean_paths, clean_to_orig, id_map_tsv

    log_progress(
        f"Sanitizing {len(set(unsafe_any)) or len(ordered_orig)} sequence ID(s) across {len(inputs)} MSA(s) "
        f"(reversible map in {id_map_tsv.name})",
        quiet=quiet,
    )
    tmp_suffix = f".tmp.{os.getpid()}.{threading.get_ident()}"
    tmp_map = id_map_tsv.with_suffix(".tsv" + tmp_suffix)
    with tmp_map.open("w", encoding="utf-8", newline="") as mf:
        mf.write("clean_id\torig_id\n")
        for orig in ordered_orig:
            mf.write(f"{orig_to_clean[orig]}\t{orig}\n")
    tmp_map.replace(id_map_tsv)

    for src, dst in zip(inputs, clean_paths):
        tmp_msa = dst.with_suffix(".afa" + tmp_suffix)
        saw_first = False
        with open_text_stream(src, zstd_bin=zstd_bin) as fin, tmp_msa.open("w", encoding="utf-8", newline="\n") as fout:
            for raw_line in fin:
                line = raw_line.lstrip("\ufeff") if not saw_first else raw_line
                saw_first = True
                if line.startswith(">"):
                    seq_id = line[1:].strip().split()[0]
                    fout.write(f">{orig_to_clean[seq_id]}\n")
                else:
                    fout.write(line)
        tmp_msa.replace(dst)

    save_checkpoint(done, spec, [id_map_tsv, *clean_paths])
    return clean_paths, clean_to_orig, id_map_tsv


def _run_settings(cfg, inputs, reps, *, dry_run):
    count = len(inputs) if cfg.msa_inputs else len(reps)
    probe = not dry_run
    workers = cfg.effective_workers(count, probe=probe)
    device = cfg.resolve_device(probe=probe)
    msa_device = cfg.resolve_msa_device(probe=probe)
    tree_device = cfg.resolve_tree_device(probe=probe)
    fallback_reasons = cfg.gpu_fallback_reasons() if probe else []
    config = {
        "requested_device": cfg.requested_device,
        "effective_device": device,
        "msa_device": msa_device,
        "tree_device": tree_device,
        "gpu_fallback_reasons": fallback_reasons,
        "effective_workers": workers,
        "worker_threads_total": workers * cfg.threads,
        "input_fasta": str(cfg.input_fasta.resolve()) if cfg.input_fasta else None,
        "msa_inputs": [str(p) for p in inputs] if cfg.msa_inputs else None,
        "output_dir": str(cfg.output_dir.resolve()),
        "replicates": [asdict(r) for r in reps],
        "n_replicates": count,
        "tools": cfg.tools.as_dict(),
    }
    for key in ("until", "msa_mode", "alphabet", "max_gap_fraction", "sanitize_ids", "dedup",
                "restore_duplicates", "root_method", "outgroup", "export_itol",
                "export_dual_support", "export_single_tree", "replicate_filter", "compact_work",
                "tree_engine", "tree_model", "tree_gamma", "double_precision", "tree_ext", "gpus",
                "threads", "workers", "use_shm", "strict_binary", "collapse_exact", "collapse_proj",
                "refit_branch_lengths", "keep_work", "force"):
        config[key] = getattr(cfg, key)
    return config


def _execution_plan(cfg, inputs, config):
    """Describe scheduled stages before checkpoint reuse or data-dependent decisions."""
    first = RUN_STAGES.index("trim") if cfg.msa_inputs else 0
    shard_mode = cfg.replicate_filter is not None
    eff_until = "tree" if (shard_mode and cfg.until in ("supermre", "analyze")) else cfg.until
    stages = list(RUN_STAGES[first:RUN_STAGES.index(eff_until) + 1])
    if cfg.msa_inputs:
        config["replicates"] = [{"name": msa_stem(p), "msa": str(p)} for p in inputs]
        if cfg.max_gap_fraction == 1:
            stages.remove("trim")
    return {
        **config,
        "dry_run": True,
        "shard_mode": shard_mode,
        "stages": stages,
        "filter_columns": "trim" in stages and cfg.max_gap_fraction < 1,
        "refit_if_binary": "supermre" in stages and cfg.refit_branch_lengths,
        "taxonomy_path": str(cfg.taxonomy_path.resolve()) if cfg.taxonomy_path else None,
        "probes": cfg.tools.inspect_paths(),
    }


def _prepare_run(cfg, inputs, config, archive_paths):
    work = cfg.output_dir / "work"
    path = work / "run_config.json"
    for reason in config.get("gpu_fallback_reasons") or []:
        log_warning(f"GPU requested but unavailable ({reason}); falling back to CPU.", quiet=cfg.quiet)
    log_progress(
        f"Device requested={cfg.requested_device} effective={config['effective_device']} "
        f"(msa={config['msa_device']}, tree={config['tree_device']}), "
        f"{config['effective_workers']} workers × {cfg.threads} threads = {config['worker_threads_total']}",
        quiet=cfg.quiet,
    )
    config["input_files"] = [file_record(p) for p in inputs]
    config["taxonomy"] = file_record(cfg.taxonomy_path) if cfg.taxonomy_path else None
    previous = read_json(path)
    changed = [k for k, v in config.items() if previous.get(k) != v]
    if previous and changed:
        log_progress("Run configuration changed. Rechecking dependent stages for " + ", ".join(changed),
                     quiet=cfg.quiet)
    if archive_paths:
        # Keep a recoverable copy of prior analysis products.
        archive = None
        for dest in archive_paths:
            if dest.exists() or dest.is_symlink():
                if archive is None:
                    archive = Path(tempfile.mkdtemp(prefix="previous_analysis_", dir=work))
                dest.rename(archive / dest.name)
    write_json_atomic(path, config)


def _resume_alignment(rep, source, cfg, alphabet, work):
    """Check a deleted raw MSA's recorded lineage all the way to a surviving output."""
    raw = work / "msa" / "raw" / f"{rep.name}.afa"
    if cfg.force or cfg.keep_work or cfg.until == "align" or raw.exists():
        return None, None
    msa = load_checkpoint(raw.with_suffix(".msa.done.json"), msa_spec(source, rep, cfg, alphabet),
                          [raw], allow_removed=True)
    if not msa:
        return None, None
    trimmed = work / "msa" / "trimmed" / raw.name
    need_alignment = cfg.until == "trim" or (cfg.refit_branch_lengths and rep.name == "none_0")
    trim = load_checkpoint(trimmed.with_suffix(".trim.done.json"), trim_spec(recorded_input(msa), cfg),
                           [trimmed], allow_removed=not need_alignment)
    if not trim:
        return None, None
    if trimmed.is_file():
        return trimmed, None
    tree = work / "trees" / f"{rep.name}.nwk"
    spec = tree_spec(recorded_input(trim), cfg, alphabet)
    if load_checkpoint(tree.with_suffix(".done.json"), spec, [tree]):
        return None, tree
    return None, None


def _align_and_trim(cfg, reps, qc, work):
    fasta = Path(qc["effective_fasta"])
    upstream = read_json(work / "qc" / "qc.done.json")["fingerprint"]
    source = {**file_record(fasta), "upstream": upstream}
    todo, trimmed, trees = [], {}, {}
    for rep in reps:
        msa, tree = _resume_alignment(rep, source, cfg, qc["alphabet"], work)
        if msa:
            trimmed[rep.name] = msa
        elif tree:
            trees[rep.name] = tree
        else:
            todo.append(rep)
    raw = []
    if todo:
        raw = run_msa_ensemble(fasta, work / "msa" / "raw", todo, cfg, qc_fingerprint=upstream,
                               alphabet=qc["alphabet"])
    if cfg.until == "align":
        return raw, trees
    if raw:
        outputs = run_msa_trimming(raw, work / "msa" / "trimmed", cfg, from_raw=True)
        trimmed.update((p.stem, p) for p in outputs)
        if not cfg.keep_work:
            for path in raw:
                path.unlink(missing_ok=True)
    return [trimmed[r.name] for r in reps if r.name in trimmed], trees


def _restore_diagnostics(directory: Path, mapping: Dict[str, str]) -> None:
    for filename in ("edges_diagnostics.tsv", "red_flags.tsv", "rogue_taxa.tsv"):
        path = directory / filename
        if not path.is_file():
            continue
        tmp = path.with_suffix(".tsv.tmp")
        with path.open(encoding="utf-8", newline="") as src, tmp.open("w", encoding="utf-8", newline="") as dest:
            rows = csv.DictReader(src, delimiter="\t")
            writer = csv.DictWriter(dest, fieldnames=rows.fieldnames, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for row in rows:
                for key in ("leaf_id", "lca_leaf_a", "lca_leaf_b"):
                    if row.get(key):
                        row[key] = mapping[row[key]]
                writer.writerow(row)
        tmp.replace(path)


def _map_taxonomy(path: Path, mapping: Dict[str, str], work: Path) -> Path:
    internal = {orig: clean for clean, orig in mapping.items()}
    has_header, _ = _inspect_taxonomy_columns(path)
    target = work / "qc" / "taxonomy_internal.tsv"
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.resolve() == path.resolve():
        raise ValueError(f"Mapped taxonomy destination conflicts with input {path}")
    with target.open("w", encoding="utf-8", newline="") as dest:
        first = True
        for row in iter_taxonomy_rows(path):
            if first and has_header:
                first = False
                dest.write("\t".join(c.replace("\t", " ") for c in row) + "\n")
                continue
            first = False
            if len(row) >= 2:
                ranks = [c.replace("\t", " ") for c in row[1:]]
                if row[0] in internal:
                    dest.write(internal[row[0]] + "\t" + "\t".join(ranks) + "\n")
                elif row[0] not in mapping:
                    dest.write(row[0].replace("\t", " ") + "\t" + "\t".join(ranks) + "\n")
    return target


def _consensus(cfg, tree_files, trimmed_files, alphabet, work, summary):
    inputs = [stage_input(p, p.with_suffix(".done.json")) for p in tree_files]
    raw = work / "consensus_raw.nwk"
    stats = work / "supermre_stats.json"
    edges = work / "supermre_edges.tsv"
    need_binary_out = cfg.refit_branch_lengths and not cfg.strict_binary
    binary_raw = (work / "consensus_binary_raw.nwk") if need_binary_out else None
    done = work / "supermre.done.json"
    spec = stage_spec("supermre", inputs, cfg.tools.identity("supermre"), threads=cfg.threads,
                      strict_binary=cfg.strict_binary, collapse_exact=cfg.collapse_exact,
                      collapse_proj=cfg.collapse_proj, binary_out=need_binary_out)
    mre_outputs = [raw, stats, edges] + ([binary_raw] if binary_raw is not None else [])
    cached = None if cfg.force else load_checkpoint(done, spec, mre_outputs)
    if not cached:
        build_consensus(tree_files, raw, supermre_bin=cfg.tools.supermre, threads=cfg.threads,
                        stats_json=stats, edge_table=edges, binary_out=binary_raw,
                        strict_binary=cfg.strict_binary,
                        collapse_exact=cfg.collapse_exact, collapse_proj=cfg.collapse_proj)
        cached = save_checkpoint(done, spec, mre_outputs)
    summary["supermre"] = read_json(stats)
    if not cfg.refit_branch_lengths:
        return raw, cached

    refitted = work / "consensus_mllen_ebc.nwk"
    refit_log = work / "logs" / "refit.log"
    meta = work / "refit.json"
    done = work / "refit.done.json"
    diag = cfg.tools.identity("superphylo_diag") if cfg.tools.superphylo_diag else engine_record(None)
    refit_inputs = [recorded_input(cached), file_record(trimmed_files[0])]
    if binary_raw is not None and binary_raw.is_file():
        refit_inputs.append(file_record(binary_raw))
    use_gpu_refit = cfg.resolve_tree_device(probe=True) == "gpu"
    refit_ext = "CUDA" if (use_gpu_refit and cfg.tree_engine == "superfasttree") else (
        "AUTO" if cfg.tree_ext.upper() == "CUDA" else cfg.tree_ext
    )
    gpu_ids = parse_gpu_ids(cfg.gpus) if use_gpu_refit else []
    spec = stage_spec("refit", refit_inputs,
                      cfg.tools.identity(cfg.tree_engine), transfer=diag, model=cfg.tree_model,
                      alphabet=alphabet, tree_gamma=cfg.tree_gamma, double_precision=cfg.double_precision,
                      threads=cfg.threads, tree_ext=refit_ext, gpus=gpu_ids)
    outputs = [refitted, meta, refit_log]
    previous = None if cfg.force else load_checkpoint(done, spec, outputs)
    if previous:
        summary["refit"] = read_json(meta)
        return refitted, previous

    result = refit_branch_lengths(
        raw, trimmed_files[0], refitted,
        tree_bin=cfg.tools.require(cfg.tree_engine),
        binary_nwk=binary_raw,
        model=cfg.tree_model, alphabet=alphabet,
        gamma=cfg.tree_gamma, double_precision=cfg.double_precision, threads=cfg.threads,
        ext=refit_ext, gpu_id=gpu_ids[0] if gpu_ids else None,
        diag_bin=cfg.tools.superphylo_diag, zstd_bin=cfg.tools.zstd, use_shm=cfg.use_shm, quiet=cfg.quiet,
        log_file=refit_log,
    )
    summary["refit"] = result
    write_json_atomic(meta, result)
    if result["status"] == "skipped":
        done.unlink(missing_ok=True)
        return raw, cached
    return refitted, save_checkpoint(done, spec, outputs)


def _resolve_working_outgroup(outgroup: List[str], mapping: Dict[str, str], qc: Optional[Dict]) -> List[str]:
    """Translate user-supplied original outgroup leaf IDs to working tree leaf IDs."""
    internal = {orig: clean for clean, orig in mapping.items()}
    dup_to_rep: Dict[str, str] = {}
    if qc and qc.get("dedup_map_tsv"):
        dm_path = Path(qc["dedup_map_tsv"])
        if dm_path.is_file():
            with dm_path.open("r", encoding="utf-8", errors="replace") as f:
                next(f, None)
                for line in f:
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) >= 2 and parts[0] and parts[1]:
                        dup_to_rep[parts[1]] = parts[0]
    resolved: List[str] = []
    seen = set()
    for orig in outgroup:
        wid = internal.get(orig) or dup_to_rep.get(orig) or orig
        if wid not in seen:
            seen.add(wid)
            resolved.append(wid)
    return resolved


def _analyze(cfg, tree_files, working_final, working_single, mapping, summary):
    out = cfg.output_dir
    viz_dir = out / "visualization"
    supp_dir = out / "supplementary"
    final_tree = out / "superphylo.nwk"
    seq_stats = None
    if summary.get("qc", {}).get("seq_stats_tsv"):
        seq_stats = load_seq_stats_tsv(Path(summary["qc"]["seq_stats_tsv"])) or None

    edge_taxa_single = None
    edge_taxa_cons = None
    supp_dir.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="sp_diag_stage_") as tmp_td:
        tmp_root = Path(tmp_td)
        cons_stage = tmp_root / "consensus"
        single_stage = tmp_root / "single_tree"

        if len(tree_files) >= 2:
            for key, target, directory, kind in (
                ("diagnostics_consensus", working_final, cons_stage, "ebc"),
                ("diagnostics_single_tree", working_single, single_stage, "sh"),
            ):
                summary[key] = run_diagnostics(target, tree_files, out_dir=directory, support_kind=kind,
                                               threads=cfg.threads, diag_bin=cfg.tools.superphylo_diag)
                if mapping:
                    _restore_diagnostics(directory, mapping)

            # Promote ONLY minimal non-empty diagnostic tables into supplementary/
            edges_out = supp_dir / "edges.tsv"
            shutil.copyfile(cons_stage / "edges_diagnostics.tsv", edges_out)
            summary["edges_tsv"] = str(edges_out)

            if tsv_has_data_rows(single_stage / "red_flags.tsv"):
                rf_out = supp_dir / "red_flags.tsv"
                shutil.copyfile(single_stage / "red_flags.tsv", rf_out)
                summary["red_flags_tsv"] = str(rf_out)

            rogue_src = (
                single_stage / "rogue_taxa.tsv"
                if tsv_has_data_rows(single_stage / "rogue_taxa.tsv")
                else (cons_stage / "rogue_taxa.tsv" if tsv_has_data_rows(cons_stage / "rogue_taxa.tsv") else None)
            )
            if rogue_src is not None:
                rog_out = supp_dir / "rogue_taxa.tsv"
                shutil.copyfile(rogue_src, rog_out)
                summary["rogue_taxa_tsv"] = str(rog_out)

            # Always emit the 1 default viewing tree: visualization/superphylo.nhx
            cons_nhx = export_nhx_tree(final_tree, cons_stage, viz_dir / "superphylo.nhx")
            if cons_nhx is not None:
                summary["nhx"] = str(cons_nhx)

            # Opt-in extra visualization exports
            if cfg.export_dual_support:
                dual_nwk = export_dual_support_tree(final_tree, cons_stage, viz_dir / "superphylo_ebc_tbe.nwk")
                if dual_nwk is not None:
                    summary["dual_support_tree"] = str(dual_nwk)

            if cfg.export_itol:
                n_rep_leaves = summary.get("representative_sequences", summary["output_tree_leaves"])
                summary["itol"] = export_itol_annotations(
                    cons_stage, viz_dir / "itol", n_leaves=n_rep_leaves,
                    support_kind="ebc", diag_meta=summary["diagnostics_consensus"],
                )

        if cfg.taxonomy_path:
            tax_dir = supp_dir / "taxonomy"
            tax = _map_taxonomy(cfg.taxonomy_path, mapping, out / "work") if mapping else cfg.taxonomy_path
            summary["taxonomy"] = evaluate_taxonomy_multi_rank(
                working_final, tax, tax_col="all", replicate_trees=tree_files, out_dir=tax_dir,
                threads=cfg.threads, diag_bin=cfg.tools.superphylo_diag, quiet=cfg.quiet,
            )
            placement = evaluate_novel_placement_multi_rank(
                final_tree, cfg.taxonomy_path, tax_col="all",
                diag_dir=cons_stage if len(tree_files) >= 2 else None,
                out_dir=tax_dir,
            )
            if placement is not None:
                summary["placement"] = placement
            if cfg.export_itol:
                leaf_set_names = set(build_leaf_hash_map(final_tree)[0].keys())
                colorstrips = export_itol_taxonomy_colorstrips(
                    cfg.taxonomy_path, viz_dir / "itol", tax_col="all", leaf_filter=leaf_set_names,
                )
                if colorstrips:
                    summary.setdefault("itol", {}).update(colorstrips)
            if len(tree_files) >= 2:
                edge_taxa_cons = summarize_edges_taxonomy(final_tree, cons_stage, cfg.taxonomy_path)
                if tsv_has_data_rows(single_stage / "red_flags.tsv"):
                    if summary.get("single_tree") and Path(summary["single_tree"]).is_file():
                        single_for_tax = Path(summary["single_tree"])
                    elif mapping:
                        single_for_tax = tmp_root / "single_restored.nwk"
                        restore_leaf_ids(working_single, Path(summary["qc"]["id_map_tsv"]), single_for_tax)
                    else:
                        single_for_tax = working_single
                    edge_taxa_single = summarize_edges_taxonomy(single_for_tax, single_stage, cfg.taxonomy_path)

        report = generate_markdown_report(summary, out / "report.md",
                                          diag_dir=cons_stage if len(tree_files) >= 2 else None,
                                          single_diag_dir=single_stage if len(tree_files) >= 2 else None,
                                          edge_taxa=edge_taxa_single,
                                          consensus_edge_taxa=edge_taxa_cons,
                                          seq_stats=seq_stats,
                                          output_root=out)
        summary["report_md"] = str(report)


def run_pipeline(cfg: RunConfig, *, dry_run: bool = False) -> Dict:
    """Validate the run, then return its plan or execute the workflow."""
    if cfg.tools.errors:
        raise ValueError(", ".join(cfg.tools.errors.values()))
    if cfg.tree_engine not in {"superfasttree", "veryfasttree"}:
        raise ValueError("Use superfasttree or veryfasttree as the tree engine")
    shard_mode = cfg.replicate_filter is not None
    if cfg.msa_inputs is not None:
        if cfg.until in ("qc", "align"):
            raise ValueError(f"--msa skips QC and alignment. Cannot use --until {cfg.until}.")
        if cfg.dedup:
            raise ValueError("--dedup requires unaligned FASTA input (-i)")
        inputs = _resolve_msa_inputs(cfg.msa_inputs)
        if shard_mode:
            inputs = select_replicates(inputs, cfg.replicate_filter, msa_stem)
        reps = []
    else:
        if not cfg.input_fasta or cfg.replicates < 1:
            raise ValueError("Provide input FASTA and a positive replicate count")
        inputs = [cfg.input_fasta]
        reps = stratified_replicates(cfg.replicates)
        if shard_mode:
            reps = select_replicates(reps, cfg.replicate_filter, lambda r: r.name)
    effective_until = "tree" if (shard_mode and cfg.until in ("supermre", "analyze")) else cfg.until
    if not 0 <= cfg.max_gap_fraction <= 1:
        raise ValueError("--max-gap must be in [0, 1]")
    if cfg.until not in RUN_STAGES:
        raise ValueError(f"Unknown stopping stage: {cfg.until}")
    if effective_until in ("tree", "supermre", "analyze"):
        if cfg.alphabet != "auto":
            build_model_flags(cfg.tree_model, cfg.alphabet)
        if cfg.tree_engine == "veryfasttree" and cfg.tree_ext.upper() == "CUDA":
            raise ValueError("GPU tree inference requires --engine superfasttree")
    out = cfg.output_dir
    work = out / "work"
    for directory in (out, work):
        if directory.exists() and not directory.is_dir():
            raise ValueError(f"Expected an output directory: {directory}")
    archive_paths = []
    if cfg.force and not shard_mode:
        archive_paths = [out / name for name in ("visualization", "supplementary", "report.md",
                                                 "diagnostics", "itol", "nhx", "taxonomy",
                                                 "summary.json", "single_tree.nwk", "superphylo_ebc_tbe.nwk")]
    targets = {(out / f).resolve() for f in (
        "superphylo.nwk", "report.md", "work/run_config.json",
        "supplementary/summary.json", "supplementary/single_tree.nwk",
        "visualization/superphylo.nhx", "visualization/superphylo_ebc_tbe.nwk",
    )}
    for src in inputs + ([cfg.taxonomy_path] if cfg.taxonomy_path else []):
        if not src.is_file() or not src.stat().st_size:
            raise ValueError(f"Missing or empty file: {src}")
        resolved = src.resolve()
        if resolved in targets:
            raise ValueError(f"Pipeline output would overwrite input {src}")
        for dest in archive_paths:
            if resolved == dest.resolve() or dest.resolve() in resolved.parents:
                raise ValueError(f"Cannot clear {dest} because it contains a run input")
    config = _run_settings(cfg, inputs, reps, dry_run=dry_run)
    if dry_run:
        return _execution_plan(cfg, inputs, config)

    work.mkdir(parents=True, exist_ok=True)
    if shard_mode:
        selected_names = [msa_stem(p) for p in inputs] if cfg.msa_inputs else [r.name for r in reps]
        log_progress(
            f"Shard mode (--replicate {cfg.replicate_filter}): running {len(selected_names)} replicate(s) "
            f"[{', '.join(selected_names[:5])}{'...' if len(selected_names) > 5 else ''}] up to stage '{effective_until}'",
            quiet=cfg.quiet,
        )
    else:
        _prepare_run(cfg, inputs, config, archive_paths)
    summary = {"n_replicates": config["n_replicates"]}
    if shard_mode:
        summary["mode"] = "shard"
        summary["replicate_filter"] = cfg.replicate_filter
        summary["selected_replicates"] = [msa_stem(p) for p in inputs] if cfg.msa_inputs else [r.name for r in reps]
        summary["until"] = effective_until
    mapping = {}
    cached_trees = {}

    summary_path = out / "supplementary" / "summary.json"

    def finish() -> Dict:
        if not shard_mode:
            write_json_atomic(summary_path, summary)
        return summary

    if cfg.msa_inputs:
        eff_inputs, mapping, id_map_tsv = _prepare_msa_inputs(
            inputs, work / "qc",
            sanitize_ids=cfg.sanitize_ids, zstd_bin=cfg.tools.zstd,
            force=cfg.force, quiet=cfg.quiet,
        )
        if id_map_tsv is not None:
            summary["qc"] = {"id_map_tsv": str(id_map_tsv)}
        alphabet = cfg.alphabet
        if alphabet == "auto":
            detected = {detect_msa_alphabet(path, zstd_bin=cfg.tools.zstd) for path in eff_inputs}
            if len(detected) != 1:
                raise ValueError("MSA alphabets disagree. Check the inputs or specify --alphabet.")
            alphabet = detected.pop()
        if cfg.until != "trim":
            build_model_flags(cfg.tree_model, alphabet)
        summary["alphabet"] = alphabet
        log_progress(f"Using {len(eff_inputs)} supplied alignments ({alphabet})", quiet=cfg.quiet)
        from_trim = cfg.max_gap_fraction < 1.0
        trimmed = run_msa_trimming(eff_inputs, work / "msa" / "trimmed", cfg) if from_trim else eff_inputs
    else:
        log_progress(f"[1/6 QC] Inspecting {cfg.input_fasta}", quiet=cfg.quiet)
        qc = run_input_qc(cfg.input_fasta, work / "qc", sanitize_ids=cfg.sanitize_ids,
                          dedup=cfg.dedup, zstd_bin=cfg.tools.zstd, force=cfg.force,
                          msa_mode=cfg.msa_mode, alphabet=cfg.alphabet)
        alphabet = qc["alphabet"]
        dropped = qc["n_dedup_dropped"]
        count = qc["n_sequences"] - dropped
        summary.update(qc=qc, alphabet=alphabet, input_sequences=qc["n_sequences"],
                       representative_sequences=count, duplicate_sequences_removed=dropped,
                       leaf_set="representatives" if cfg.dedup else "all")
        if dropped:
            log_progress(f"--dedup removed {dropped} duplicate sequences. The tree will contain "
                         f"{count} representative leaves. See {qc['dedup_map_tsv']}.", quiet=cfg.quiet)
        if qc.get("n_trailing_stops_stripped", 0):
            log_progress(
                f"Stripped trailing stop codons ('*') from {qc['n_trailing_stops_stripped']} protein sequence(s).",
                quiet=cfg.quiet,
            )
        if qc.get("n_internal_stops", 0):
            log_warning(
                f"Detected internal stop codons ('*') in {qc['n_internal_stops']} sequence(s) "
                "(possible pseudogenes, frameshifts, or translation table mismatch).",
                quiet=cfg.quiet,
            )
        if qc.get("n_short_fragments", 0):
            log_warning(
                f"Detected {qc['n_short_fragments']} short fragment sequence(s) (<50% of median length "
                f"{qc['median_len']:.0f}); check work/qc/seq_stats.tsv if rogue taxa appear.",
                quiet=cfg.quiet,
            )
        if qc["id_map_tsv"]:
            with Path(qc["id_map_tsv"]).open(encoding="utf-8") as f:
                next(f)
                mapping = dict(line.rstrip("\r\n").split("\t", 1) for line in f)
        if effective_until == "qc":
            return finish()
        if effective_until not in ("align", "trim"):
            build_model_flags(cfg.tree_model, alphabet)
        log_progress(f"[2/6 MSA] Checking {len(reps)} replicates", quiet=cfg.quiet)
        trimmed, cached_trees = _align_and_trim(cfg, reps, qc, work)
        from_trim = True
        if effective_until == "align":
            summary["msa_files"] = [str(p) for p in trimmed]
            return finish()

    summary["trimmed_files"] = [str(p) for p in trimmed]
    trim_warnings = []
    for tpath in trimmed:
        tdone = read_json(tpath.with_name(f"{tpath.stem}.trim.done.json"))
        if tdone.get("n_all_gap_seqs", 0) > 0:
            trim_warnings.append({
                "replicate": tpath.stem,
                "n_all_gap_seqs": tdone["n_all_gap_seqs"],
                "all_gap_ids": [mapping.get(x, x) for x in tdone.get("all_gap_ids", [])],
            })
    if trim_warnings:
        summary["trim_warnings"] = trim_warnings
    if effective_until == "trim":
        return finish()

    log_progress(f"[4/6 Tree] Checking {summary['n_replicates']} trees ({cfg.tree_engine})", quiet=cfg.quiet)
    tree_files = (run_tree_ensemble(trimmed, work / "trees", cfg, alphabet=alphabet, from_trim=from_trim)
                  if trimmed else [])
    if cached_trees:
        cached_trees.update((p.stem, p) for p in tree_files)
        tree_files = [cached_trees[r.name] for r in reps]
    summary["tree_files"] = [str(p) for p in tree_files]
    if effective_until == "tree":
        return finish()

    log_progress("[5/6 SuperMRE] Checking consensus and branch lengths", quiet=cfg.quiet)
    working_final, parent = _consensus(cfg, tree_files, trimmed, alphabet, work, summary)
    if cfg.compact_work and cfg.msa_inputs is None:
        removed_trimmed = 0
        trim_dir = work / "msa" / "trimmed"
        if trim_dir.is_dir():
            for p in sorted(trim_dir.glob("*.afa")):
                if cfg.refit_branch_lengths and p.name == "none_0.afa":
                    continue
                p.unlink(missing_ok=True)
                removed_trimmed += 1
        if removed_trimmed:
            log_progress(
                f"Compacted work/msa/trimmed/ (removed {removed_trimmed} intermediate alignments; checkpoints preserved)",
                quiet=cfg.quiet,
            )
    working_outgroup = (_resolve_working_outgroup(cfg.outgroup, mapping, summary.get("qc"))
                        if cfg.outgroup else None)
    eff_root_method = cfg.root_method
    if eff_root_method == "none" and working_outgroup:
        eff_root_method = "outgroup"
    summary["root_method"] = eff_root_method
    if eff_root_method != "none":
        rooted_working = work / "consensus_rooted.nwk"
        root_meta = root_tree(working_final, rooted_working, method=eff_root_method, outgroup=working_outgroup)
        if root_meta is not None:
            working_final = rooted_working
            if cfg.outgroup:
                root_meta = {**root_meta, "outgroup": list(cfg.outgroup)}
                if not root_meta.get("monophyletic", True):
                    log_warning(
                        f"Outgroup is not strictly monophyletic in consensus (F1={root_meta['outgroup_f1']*100:.1f}%, "
                        f"core={root_meta['core_outgroup']}/{root_meta['outgroup_size']}); rooted on best-F1 edge.",
                        quiet=cfg.quiet,
                    )
            summary["rooting"] = root_meta
    final = out / "superphylo.nwk"
    if mapping:
        restored = restore_leaf_ids(working_final, Path(summary["qc"]["id_map_tsv"]), final)
        if restored != len(mapping) or build_leaf_hash_map(final)[0].keys() != set(mapping.values()):
            raise RuntimeError("Restored Newick leaf IDs do not match the input representatives")
        summary["restored_leaf_ids"] = restored
    else:
        shutil.copyfile(working_final, final)

    working_single = tree_files[0]
    if len(tree_files) >= 2:
        if eff_root_method != "none":
            rooted_single = work / "single_tree_rooted.nwk"
            try:
                root_tree(tree_files[0], rooted_single, method=eff_root_method, outgroup=working_outgroup)
                working_single = rooted_single
            except ValueError as exc:
                log_warning(f"Could not root single-tree representative ({eff_root_method}): {exc}", quiet=cfg.quiet)
        if cfg.export_single_tree:
            single_out = out / "supplementary" / "single_tree.nwk"
            single_out.parent.mkdir(parents=True, exist_ok=True)
            if mapping:
                restore_leaf_ids(working_single, Path(summary["qc"]["id_map_tsv"]), single_out)
            else:
                shutil.copyfile(working_single, single_out)
            summary["single_tree"] = str(single_out)

    if cfg.restore_duplicates and summary.get("qc", {}).get("dedup_map_tsv"):
        id_map_p = Path(summary["qc"]["id_map_tsv"]) if mapping else None
        n_dups = restore_duplicate_leaves(final, Path(summary["qc"]["dedup_map_tsv"]), final, id_map_tsv=id_map_p)
        summary["restored_duplicate_leaves"] = n_dups
        summary["leaf_set"] = "all_restored"

    summary["output_tree"] = str(final)
    summary["support_kind"] = "ebc"
    summary["topology"] = inspect_tree(final)
    leaves = summary["topology"]["n_leaves"]
    summary["output_tree_leaves"] = leaves
    if cfg.msa_inputs:
        summary.update(input_sequences=leaves, representative_sequences=leaves,
                       duplicate_sequences_removed=0, leaf_set="all")
    expected_leaves = (summary["input_sequences"]
                       if summary.get("leaf_set") == "all_restored"
                       else summary["representative_sequences"])
    if leaves != expected_leaves:
        raise RuntimeError(f"Expected {expected_leaves} output leaves, found {leaves}")
    if cfg.until == "supermre":
        return finish()

    log_progress("[6/6 Analyze] Checking diagnostics, taxonomy and report", quiet=cfg.quiet)
    sources = [recorded_input(parent), file_record(final)]
    if mapping:
        sources.append(file_record(Path(summary["qc"]["id_map_tsv"])))
    if cfg.taxonomy_path:
        sources.append(file_record(cfg.taxonomy_path))
    engine = cfg.tools.identity("superphylo_diag") if cfg.tools.superphylo_diag else engine_record(None)
    spec = stage_spec("analyze", sources, engine, threads=cfg.threads, support_kinds=["ebc", "sh"],
                      report_schema=8, root_method=cfg.root_method, outgroup=cfg.outgroup,
                      export_itol=cfg.export_itol, export_dual_support=cfg.export_dual_support,
                      export_single_tree=cfg.export_single_tree,
                      restore_duplicates=cfg.restore_duplicates,
                      refit=summary.get("refit", {}).get("status"), leaf_set=summary["leaf_set"])
    done = work / "analyze.done.json"
    outputs = [summary_path, out / "report.md"]
    if summary.get("single_tree"):
        outputs.append(Path(summary["single_tree"]))

    def analysis_outputs():
        files = list(outputs)
        for folder in ("visualization", "supplementary"):
            files.extend(sorted(p for p in (out / folder).rglob("*") if p.is_file()))
        return files

    if not cfg.force and load_checkpoint(done, spec, analysis_outputs()):
        previous = read_json(summary_path)
        if previous.get("trimmed_files") == summary["trimmed_files"]:
            return previous
    _analyze(cfg, tree_files, working_final, working_single, mapping, summary)
    finish()
    save_checkpoint(done, spec, analysis_outputs())
    return summary
