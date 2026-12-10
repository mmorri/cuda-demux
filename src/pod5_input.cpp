#include "pod5_input.h"
#include "pod5_script.h"
#include "pod5_traceback.h"

#include <cerrno>
#include <cstring>
#include <cstdlib>
#include <fcntl.h>
#include <signal.h>
#include <spawn.h>
#include <stdexcept>
#include <sys/wait.h>
#include <unistd.h>

extern char** environ;

Pod5Input::Pod5Input(const std::string& input, const std::string& model, int device) {
    const std::string index = std::to_string(device);
    const char* python = std::getenv("CUDA_DEMUX_PYTHON");
    if (!python || !*python) python = "python3";
    const char* argv[] = {python, "-c", pod5_script, input.c_str(), model.c_str(), index.c_str(), pod5_ptx, nullptr};
    int pipefd[2];
    if (pipe2(pipefd, O_CLOEXEC) < 0)
        throw std::runtime_error("Cannot open basecaller pipe: " + std::string(std::strerror(errno)));
    posix_spawn_file_actions_t actions;
    int err = posix_spawn_file_actions_init(&actions);
    if (err == 0) {
        err = posix_spawn_file_actions_adddup2(&actions, pipefd[1], STDOUT_FILENO);
        if (err == 0)
            err = posix_spawnp(&pid_, argv[0], &actions, nullptr, const_cast<char**>(argv), environ);
        posix_spawn_file_actions_destroy(&actions);
    }
    ::close(pipefd[1]);
    if (err != 0) {
        ::close(pipefd[0]);
        throw std::runtime_error("Starting POD5 worker " + std::string(python) + ": " + std::strerror(err));
    }
    fd_ = pipefd[0];
}

gzFile Pod5Input::take_stream() {
    gzFile stream = gzdopen(fd_, "rb");
    if (!stream) throw std::runtime_error("Cannot read basecaller pipe");
    fd_ = -1;  // gzdopen transferred ownership to the FASTQ reader.
    return stream;
}

void Pod5Input::finish(const std::string& detail) {
    int status;
    pid_t ret;
    do { ret = waitpid(pid_, &status, 0); } while (ret < 0 && errno == EINTR);
    if (ret < 0) throw std::runtime_error("Waiting for POD5 basecaller: " + std::string(std::strerror(errno)));
    pid_ = -1;
    std::string failure;
    if (WIFSIGNALED(status)) failure = "terminated by signal " + std::to_string(WTERMSIG(status));
    else if (WIFEXITED(status) && WEXITSTATUS(status) != 0)
        failure = "exited with code " + std::to_string(WEXITSTATUS(status));
    if (!failure.empty())
        throw std::runtime_error("POD5 basecaller " + failure + (detail.empty() ? "" : ". " + detail));
}

Pod5Input::~Pod5Input() {
    if (fd_ >= 0) ::close(fd_);
    if (pid_ > 0) {
        kill(pid_, SIGTERM);
        while (waitpid(pid_, nullptr, 0) < 0 && errno == EINTR) {}
    }
}
