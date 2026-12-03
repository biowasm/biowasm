// Declarations for the functions in wasi-extras.c, which wasi-sdk's headers don't have.
// C++ tools need them (C assumes a declaration): compile with "-include wasi-extras.h"

#include <stdio.h>
#include <sys/types.h>

#ifdef __cplusplus
extern "C" {
#endif

int mkstemp(char *path);
char *mkdtemp(char *path);
FILE *popen(const char *command, const char *mode);
pid_t getppid(void);
uid_t getuid(void);
uid_t geteuid(void);
gid_t getgid(void);
gid_t getegid(void);
mode_t umask(mode_t mask);
int mknod(const char *path, mode_t mode, dev_t device);
int mkfifo(const char *path, mode_t mode);

#ifdef __cplusplus
}
#endif
