#pragma once

#include <charconv>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

inline void check_outputs(const std::vector<std::string> &inputs,
                          const std::vector<std::string> &outputs) {
    namespace fs = std::filesystem;
    auto paths = inputs;
    for (const auto &out : outputs) {
        if (out.empty()) continue;
        const auto path = fs::weakly_canonical(fs::absolute(out));
        for (const auto &other : paths) {
            if (other.empty()) continue;
            if (path == fs::weakly_canonical(fs::absolute(other)) ||
                (fs::exists(out) && fs::exists(other) && fs::equivalent(out, other))) {
                throw std::runtime_error("Conflicting output path " + out + " and " + other);
            }
        }
        paths.push_back(out);
    }
    for (const auto &out : outputs) {
        const auto parent = fs::path(out).parent_path();
        if (!parent.empty()) fs::create_directories(parent);
    }
}

inline int parse_int_arg(const std::string &option, const std::string &text, int minimum = 1) {
    int value = 0;
    const char *end = text.data() + text.size();
    auto parsed = std::from_chars(text.data(), end, value);
    if (parsed.ec != std::errc() || parsed.ptr != end || value < minimum)
        throw std::invalid_argument(option + " requires an integer >= " + std::to_string(minimum));
    return value;
}

inline double parse_fraction_arg(const std::string &option, const std::string &text) {
    size_t used = 0;
    double value = 0;
    try {
        value = std::stod(text, &used);
    } catch (const std::logic_error &) {
        throw std::invalid_argument(option + " requires a fraction in [0, 1]");
    }
    if (used != text.size() || text.find_first_not_of("0123456789.+-eE") != std::string::npos ||
        !std::isfinite(value) || value < 0 || value > 1)
        throw std::invalid_argument(option + " requires a finite fraction in [0, 1]");
    return value;
}

inline void finish_output(std::ofstream &out, const std::string &path) {
    out.flush();
    out.close();
    if (!out) throw std::runtime_error("Failed to write " + path);
}

inline void check_stdout() {
    if (std::fflush(stdout) || std::ferror(stdout))
        throw std::runtime_error("Failed to write standard output");
}
