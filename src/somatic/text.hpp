// Small text helpers shared by every SOMatic tool.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace somatic {

// An error the user can act on. Tools print it and exit with status 1.
struct Error : std::runtime_error {
    using std::runtime_error::runtime_error;
};

// Splits on every delimiter. Like std::getline, a trailing delimiter does not
// add an empty last field.
std::vector<std::string_view> splitView(std::string_view text, char delimiter);
std::vector<std::string> split(std::string_view text, char delimiter);

// Parses the number at the start of `text`. Returns false when there is none.
bool parseNumber(std::string_view text, double& value);

// Parses a whole number, or throws an Error that names `what`.
long long parseInteger(std::string_view text, const std::string& what);

// Reads lines that end in \n, \r\n or a bare \r (old Mac files).
class LineReader {
public:
    explicit LineReader(const std::string& path);
    bool next(std::string& line);

private:
    std::ifstream file_;
    std::vector<char> buffer_;
    size_t position_ = 0;
    size_t filled_ = 0;
    bool afterCarriageReturn_ = false;

    bool fill();
};

std::ofstream openForWriting(const std::string& path);

}  // namespace somatic
