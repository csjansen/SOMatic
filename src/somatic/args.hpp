// Command line options in SOMatic's "-Name value" style.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <thread>

#include "text.hpp"

namespace somatic {

class Args {
public:
    // `values` are the options that take a value, `switches` those that don't.
    // An option that is in neither is reported, because a misspelt one used to
    // be ignored without a word.
    Args(int argc, char** argv, std::set<std::string> values, std::set<std::string> switches = {}) {
        for (int i = 1; i < argc; ++i) {
            const std::string name = argv[i];
            if (switches.count(name)) {
                given_[name] = "";
            } else if (values.count(name)) {
                given_[name] = i + 1 < argc ? argv[++i] : "";
            } else {
                std::cerr << "Warning: ignoring unknown option " << name << '\n';
            }
        }
    }

    bool has(const std::string& name) const { return given_.count(name) > 0; }

    std::string text(const std::string& name, const std::string& fallback = "") const {
        const auto found = given_.find(name);
        return found == given_.end() ? fallback : found->second;
    }

    std::string required(const std::string& name) const {
        if (text(name).empty()) throw Error("Missing required option " + name);
        return text(name);
    }

    template <typename Number>
    Number number(const std::string& name, Number fallback) const {
        if (!has(name)) return fallback;
        std::istringstream stream(text(name));
        Number value;
        if (!(stream >> value)) throw Error("Option " + name + " needs a number");
        return value;
    }

    int positive(const std::string& name, int fallback) const {
        const int value = number(name, fallback);
        if (value < 1) throw Error("Option " + name + " must be 1 or more");
        return value;
    }

    int requiredPositive(const std::string& name) const {
        required(name);
        return positive(name, 1);
    }

    int threads() const {
        return positive("-Threads", std::max(1u, std::thread::hardware_concurrency()));
    }

private:
    std::map<std::string, std::string> given_;
};

// Wraps a tool's body so that every tool reports errors in the same way.
template <typename Body>
int runTool(int argc, const char* usage, Body body) {
    if (argc < 2) {
        std::cout << usage;
        return 0;
    }
    try {
        body();
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}

}  // namespace somatic
