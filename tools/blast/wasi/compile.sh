#!/bin/bash
set -e

# The toolkit generates some of its code with its own tool, which has to run on this machine
./configure CC=gcc CXX=g++ AR="/usr/bin/ar cr" RANLIB=/usr/bin/ranlib --without-caution --with-projects=scripts/projects/datatool/project.lst --with-build-root=native
make -j4 -C native/build all_p

# System headers that WASI lacks or keeps short, borrowed from Emscripten's libc so that the toolkit's
# code for networking, processes, signals and users compiles. Local searches never reach that code
HEADERS="netdb.h resolv.h arpa/nameser.h net/if.h sys/socket.h sys/un.h sys/ioctl.h bits/socket.h bits/ioctl.h bits/ioctl_fix.h"
HEADERS="$HEADERS unistd.h signal.h bits/signal.h sys/wait.h sys/resource.h bits/resource.h"
HEADERS="$HEADERS sys/ipc.h sys/sem.h sys/shm.h bits/ipc.h bits/ipcstat.h bits/sem.h bits/shm.h"
HEADERS="$HEADERS pwd.h grp.h termios.h bits/termios.h syslog.h sys/sysmacros.h"
for header in $HEADERS; do
	mkdir -p wasi-headers/$(dirname $header)
	cp $(em-config CACHE)/sysroot/include/$header wasi-headers/$header
done

# -D__unix__: the bundled TLS library only knows Unix and Windows
# -Uru_maxrss: Emscripten's sys/resource.h has that field, so undo the stand-in for it in WASI_CFLAGS
# ac_cv_func_*: the toolkit insists that a Unix has these two functions
./configure AR="$AR cr" ac_cv_func_getpass=yes ac_cv_func_getpwuid=yes \
  CPPFLAGS="-D__unix__ -I$PWD/wasi-headers $WASI_CFLAGS -Uru_maxrss" \
  CFLAGS="-O3" CXXFLAGS="-O3 -include new -include exception -include wasi-extras.h $WASI_EXCEPTIONS_CFLAGS" \
  --with-static \
  --without-debug \
  --without-mt \
  --without-openmp \
  --without-dll \
  --without-vdb \
  --without-ngs \
  --without-gnutls \
  --without-gcrypt \
  --without-ncbicrypt \
  --without-curl \
  --without-mysql \
  --without-bdb \
  --without-sybase \
  --without-ftds \
  --without-gui \
  --without-opengl \
  --without-z \
  --without-bz2 \
  --without-lzo \
  --without-zstd \
  --without-pcre \
  --without-pcre2 \
  --without-expat \
  --without-libxml \
  --without-libxslt \
  --without-lmdb \
  --without-boost \
  --without-sablot \
  --without-xerces \
  --without-xalan \
  --without-strip \
  --without-caution \
  --host=wasm32-unknown-none \
  --with-projects=scripts/projects/blast/project.lst \
  --with-build-root=wasm

NCBI_DATATOOL_PATH="$(realpath native/bin)" make -j4 -C wasm/build all_p \
	LDFLAGS="$WASI_LDFLAGS $WASI_EXCEPTIONS_LDFLAGS -lsqlite3"

for program in blastn blastp blastx tblastn tblastx makeblastdb blastdbcmd blast_formatter; do
	cp wasm/bin/$program ../wasi/build/$program.wasm
done
