// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#include "FileNames.hpp"

#include <algorithm>
#include <cstdlib>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <shellapi.h>
#ifdef _MSC_VER
#pragma comment(lib, "shell32")
#endif
#endif

namespace josaic::engine::FileNames {

#ifdef _WIN32
namespace {
std::string utf8(const std::wstring& wide) {
    if (wide.empty()) { return {}; }
    const int length = static_cast<int>(wide.size());
    std::string narrow(WideCharToMultiByte(CP_UTF8, 0, wide.data(), length, nullptr, 0, nullptr, nullptr), '\0');
    WideCharToMultiByte(CP_UTF8, 0, wide.data(), length, narrow.data(), static_cast<int>(narrow.size()), nullptr, nullptr);
    return narrow;
}

bool plain(const std::string& name) {
    return std::all_of(name.begin(), name.end(), [](unsigned char c) { return c < 0x80; });
}

UINT consoleCodePage = 0;
} // namespace

std::filesystem::path path(const std::string& name) {
    if (plain(name)) { return std::filesystem::path(name); }
    const int length = static_cast<int>(name.size());
    const int count = MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, name.data(), length, nullptr, 0);
    if (count == 0) { return std::filesystem::path(name); }
    std::wstring wide(count, L'\0');
    MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, name.data(), length, wide.data(), count);
    return std::filesystem::path(wide);
}

std::string text(const std::filesystem::path& path) { return utf8(path.wstring()); }

std::vector<std::string> arguments(int argc, const char** argv) {
    int count = 0;
    wchar_t** wide = CommandLineToArgvW(GetCommandLineW(), &count);
    if (!wide) { return {argv, argv + argc}; }
    std::vector<std::string> result;
    for (int k = 0; k < count; ++k) { result.push_back(utf8(wide[k])); }
    LocalFree(wide);
    // Messages repeat the names, so a console has to read UTF-8 for as long as the program runs.
    if (!std::all_of(result.begin(), result.end(), plain)) {
        consoleCodePage = GetConsoleOutputCP();
        if (consoleCodePage != 0 && SetConsoleOutputCP(CP_UTF8)) { std::atexit([] { SetConsoleOutputCP(consoleCodePage); }); }
    }
    return result;
}
#else
std::filesystem::path path(const std::string& name) { return std::filesystem::path(name); }

std::string text(const std::filesystem::path& path) { return path.string(); }

std::vector<std::string> arguments(int argc, const char** argv) { return {argv, argv + argc}; }
#endif

} // namespace josaic::engine::FileNames
