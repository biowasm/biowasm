// main() for Nim tools (see EM_NIM_FLAGS). Aioli calls main() once per command, and Nim's own
// main() would initialize the Nim runtime and every imported module each time, corrupting memory
#include <stdbool.h>
#include <stdio.h>

void NimMain(void);
void nimRun(void);
extern int nim_program_result;

// Nim's standard library reads the command line from these
int cmdCount;
char **cmdLine;
char **gEnv;

int main(int argc, char **argv, char **env) {
	static bool initialized = false;
	cmdCount = argc;
	cmdLine = argv;
	gEnv = env;
	nim_program_result = 0;

	if (!initialized) {
		initialized = true;
		NimMain();
	} else {
		// Runs NimMainModule(), even if the previous command ended on an unhandled exception
		nimRun();
	}
	// Tools leave files open for the end of the process to flush, which never comes here
	fflush(NULL);
	return nim_program_result;
}
