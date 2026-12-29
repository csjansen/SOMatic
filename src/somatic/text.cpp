#include "text.hpp"

#include <charconv>
#include <cstdlib>
#include <cstring>

namespace somatic {

std::vector<std::string_view> splitView(std::string_view text, char delimiter) {
    std::vector<std::string_view> fields;
    size_t begin = 0;
    while (begin < text.size()) {
        size_t end = text.find(delimiter, begin);
        if (end == std::string_view::npos) end = text.size();
        fields.push_back(text.substr(begin, end - begin));
        begin = end + 1;
    }
    return fields;
}

std::vector<std::string> split(std::string_view text, char delimiter) {
    const auto views = splitView(text, delimiter);
    return {views.begin(), views.end()};
}

bool parseNumber(std::string_view text, double& value) {
    while (!text.empty() && (text.front() == ' ' || text.front() == '\t')) text.remove_prefix(1);
    if (!text.empty() && text.front() == '+') text.remove_prefix(1);
    // Only digits, a sign or a point can start a number here, so "NA", "nan"
    // and "inf" are reported as missing instead of poisoning every distance.
    if (text.empty() || !std::strchr("0123456789-.", text.front())) return false;
#if defined(__cpp_lib_to_chars)
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    if (result.ec == std::errc::result_out_of_range) {
        value = 0;
        return true;
    }
    return result.ec == std::errc() && value - value == 0;
#else
    const std::string copy(text);
    char* end = nullptr;
    value = std::strtod(copy.c_str(), &end);
    return end != copy.c_str() && value - value == 0;
#endif
}

long long parseInteger(std::string_view text, const std::string& what) {
    long long value = 0;
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    if (text.empty() || result.ec != std::errc())
        throw Error("Expected a whole number for " + what + ", got \"" + std::string(text) + "\"");
    return value;
}

LineReader::LineReader(const std::string& path)
    : file_(path, std::ios::binary), buffer_(1 << 20) {
    if (!file_) throw Error("Cannot open " + (path.empty() ? "a file with an empty name" : path));
}

bool LineReader::fill() {
    file_.read(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
    filled_ = static_cast<size_t>(file_.gcount());
    position_ = 0;
    return filled_ > 0;
}

bool LineReader::next(std::string& line) {
    line.clear();
    bool any = false;
    while (position_ < filled_ || fill()) {
        if (afterCarriageReturn_) {
            afterCarriageReturn_ = false;
            if (buffer_[position_] == '\n') {
                ++position_;
                continue;
            }
        }
        any = true;
        size_t end = position_;
        while (end < filled_ && buffer_[end] != '\n' && buffer_[end] != '\r') ++end;
        line.append(buffer_.data() + position_, end - position_);
        if (end < filled_) {
            afterCarriageReturn_ = buffer_[end] == '\r';
            position_ = end + 1;
            return true;
        }
        position_ = end;
    }
    return any;
}

std::ofstream openForWriting(const std::string& path) {
    std::ofstream file(path);
    if (!file) throw Error("Cannot write to " + (path.empty() ? "a file with an empty name" : path));
    return file;
}

}  // namespace somatic
