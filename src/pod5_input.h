#pragma once

#include <string>
#include <sys/types.h>
#include <zlib.h>

// Owns the producer process until its exit status has been checked.
class Pod5Input {
public:
    Pod5Input(const std::string& input, const std::string& model, int device);
    ~Pod5Input();
    Pod5Input(const Pod5Input&) = delete;
    Pod5Input& operator=(const Pod5Input&) = delete;

    gzFile take_stream();
    void finish(const std::string& detail = {});

private:
    int fd_ = -1;
    pid_t pid_ = -1;
};
