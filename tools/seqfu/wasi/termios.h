// WASI has no terminals and so no termios.h. This is enough of one for SeqFu's interactive
// viewers to compile; they are told that there is no terminal

#include <errno.h>

typedef unsigned int tcflag_t;
typedef unsigned char cc_t;
typedef unsigned int speed_t;

struct termios {
	tcflag_t c_iflag, c_oflag, c_cflag, c_lflag;
	cc_t c_cc[32];
	speed_t c_ispeed, c_ospeed;
};

#define ECHO 0000010
#define ICANON 0000002
#define TCSANOW 0
#define VMIN 6

static inline int tcgetattr(int fd, struct termios *settings) {
	errno = ENOTTY;
	return -1;
}

static inline int tcsetattr(int fd, int when, const struct termios *settings) {
	errno = ENOTTY;
	return -1;
}
