// Functions that tools call but wasi-sdk's libc doesn't have. WASI_SDK in bin/shared.sh builds
// this into wasi-sdk as libwasi-extras.a, and WASI_LDFLAGS links it into every WASI tool.

#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

// The "XXXXXX" that a template has to end with, or NULL
static char *suffix(char *template) {
	size_t length = strlen(template);
	if (length < 6 || strcmp(template + length - 6, "XXXXXX") != 0) {
		errno = EINVAL;
		return NULL;
	}
	return template + length - 6;
}

static int randomize(char *suffix) {
	unsigned char bytes[6];
	if (getentropy(bytes, sizeof bytes) != 0)
		return -1;
	for (int i = 0; i < 6; i++)
		suffix[i] = "abcdefghijklmnopqrstuvwxyz0123456789"[bytes[i] % 36];
	return 0;
}

// Create and open a file with a unique name
int mkstemp(char *template) {
	char *end = suffix(template);
	if (end == NULL)
		return -1;
	for (int attempt = 0; attempt < 100; attempt++) {
		if (randomize(end) != 0)
			return -1;
		int fd = open(template, O_RDWR | O_CREAT | O_EXCL, 0600);
		if (fd >= 0 || errno != EEXIST)
			return fd;
	}
	return -1;
}

// Create a folder with a unique name
char *mkdtemp(char *template) {
	char *end = suffix(template);
	if (end == NULL)
		return NULL;
	for (int attempt = 0; attempt < 100; attempt++) {
		if (randomize(end) != 0)
			return NULL;
		if (mkdir(template, 0700) == 0)
			return template;
		if (errno != EEXIST)
			return NULL;
	}
	return NULL;
}

// WASI has no file permissions, so there is nothing to change. wasi-sdk's own chmod always fails,
// which stops tools that treat that as an error, so "-Wl,--wrap=chmod" sends calls here instead
int __wrap_chmod(const char *path, mode_t mode) {
	return 0;
}

// WASI cannot start other programs. Failing here lets a tool report the error and clean up,
// where a missing popen would stop it on the spot
FILE *popen(const char *command, const char *mode) {
	errno = ENOSYS;
	return NULL;
}

// WASI has no processes, so there is no parent to name
pid_t getppid(void) {
	return 0;
}

// WASI has no users, so answer as user 0, who is allowed everything
uid_t getuid(void) { return 0; }
uid_t geteuid(void) { return 0; }
gid_t getgid(void) { return 0; }
gid_t getegid(void) { return 0; }

// WASI has no file permissions, so there is no mask to change
mode_t umask(mode_t mask) {
	return 0;
}

// WASI cannot create devices or named pipes
int mknod(const char *path, mode_t mode, dev_t device) {
	errno = ENOSYS;
	return -1;
}

int mkfifo(const char *path, mode_t mode) {
	errno = ENOSYS;
	return -1;
}

// WASI has no signals, so there are no handlers to set
int sigaction(int signal, const void *action, void *previous) {
	errno = ENOSYS;
	return -1;
}

// WASI has no system calls. Nim asks for random bytes with syscall(SYS_getrandom, buffer, size,
// flags), where WASI_NIM_FLAGS defines SYS_getrandom as 0; any other call fails
long syscall(long number, void *buffer, int size, int flags) {
	if (number != 0 || getentropy(buffer, size) != 0) {
		errno = ENOSYS;
		return -1;
	}
	return size;
}
