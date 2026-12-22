#include <stdint.h>
#include <stddef.h>

__attribute__((weak, import_module("wasi_snapshot_preview1"), import_name("proc_exit")))
_Noreturn void __imported_wasi_snapshot_preview1_proc_exit(uint32_t rval);
_Noreturn void __imported_wasi_snapshot_preview1_proc_exit(uint32_t rval) {
    (void)rval;
    __builtin_trap();
}

__attribute__((weak))
int32_t __imported_wasi_snapshot_preview1_fd_close(int32_t fd) {
    (void)fd;
    return 8;
}

__attribute__((weak))
int32_t __imported_wasi_snapshot_preview1_fd_seek(int32_t fd, int64_t offset, uint32_t whence, uint64_t *newoffset) {
    (void)fd; (void)offset; (void)whence;
    if (newoffset) *newoffset = 0;
    return 8;
}

__attribute__((weak))
int32_t __imported_wasi_snapshot_preview1_fd_write(int32_t fd, const void *iovs, size_t iovs_len, size_t *nwritten) {
    (void)fd; (void)iovs; (void)iovs_len;
    if (nwritten) *nwritten = 0;
    return 8;
}

__attribute__((weak))
int32_t __imported_wasi_snapshot_preview1_fd_read(int32_t fd, const void *iovs, size_t iovs_len, size_t *nread) {
    (void)fd; (void)iovs; (void)iovs_len;
    if (nread) *nread = 0;
    return 8;
}

__attribute__((weak))
int32_t __imported_wasi_snapshot_preview1_environ_sizes_get(size_t *argc, size_t *argv_buf_size) {
    if (argc) *argc = 0;
    if (argv_buf_size) *argv_buf_size = 0;
    return 0;
}

__attribute__((weak))
int32_t __imported_wasi_snapshot_preview1_environ_get(uint8_t **environ_ptrs, uint8_t *environ_buf) {
    (void)environ_ptrs; (void)environ_buf;
    return 0;
}

__attribute__((weak))
int32_t __imported_wasi_snapshot_preview1_clock_time_get(uint32_t id, uint64_t precision, uint64_t *time_out) {
    (void)id; (void)precision;
    if (time_out) *time_out = 0;
    return 0;
}

__attribute__((weak))
int32_t __imported_wasi_snapshot_preview1_sched_yield(void) {
    return 0;
}

__attribute__((weak))
int32_t __imported_wasi_snapshot_preview1_poll_oneoff(const void *in, void *out, size_t nsubscriptions, size_t *nevents) {
    (void)in; (void)out; (void)nsubscriptions;
    if (nevents) *nevents = 0;
    return 0;
}
