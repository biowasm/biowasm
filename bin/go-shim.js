// biowasm Go shim v1 (bin/go-shim.js)
// Runs a WASI preview 1 program (e.g. Go's GOOS=wasip1) on top of this Emscripten module's
// filesystem, so Aioli can treat it like any other tool. Added with --post-js, which Emscripten
// runs inside the async module factory once the filesystem is ready; see EM_GO.
await (async () => {
	const ERRNO = { BADF: 8, INVAL: 28, IO: 29, NOSYS: 52 };
	const FILETYPE = { UNKNOWN: 0, CHAR: 2, DIR: 3, FILE: 4, LINK: 7 };
	const decoder = new TextDecoder();
	const encoder = new TextEncoder();

	// Compiled once, instantiated on every callMain()
	const program = await WebAssembly.compileStreaming(fetch(locateFile(`${Module["thisProgram"]}.wasm`)));

	class Exit {
		constructor(code) { this.code = code; }
	}

	function run(args) {
		let memory = null;
		const view = () => new DataView(memory.buffer);
		const bytes = (ptr, len) => new Uint8Array(memory.buffer, ptr, len);
		const str = (ptr, len) => decoder.decode(bytes(ptr, len));

		// File descriptors 0-2 are Emscripten's own streams; 3 is "/", the only preopened folder
		const fds = new Map([[3, { path: "/", stream: FS.open("/", 0) }]]);
		let fdNext = 4;
		const get = fd => {
			const file = fd < 3 ? { stream: FS.streams[fd] } : fds.get(fd);
			if(!file?.stream)
				throw new FS.ErrnoError(ERRNO.BADF);
			return file;
		};
		const resolve = (fd, ptr, len) => PATH.join2(get(fd).path, str(ptr, len));

		// Emscripten uses the same errno values as WASI
		const syscall = fn => (...params) => {
			try {
				return fn(...params) || 0;
			} catch(error) {
				if(error instanceof Exit)
					throw error;
				if(typeof error?.errno === "number")
					return error.errno;
				err(`WASI: ${error}`);
				return ERRNO.IO;
			}
		};

		const filetype = mode => FS.isDir(mode) ? FILETYPE.DIR : FS.isFile(mode) ? FILETYPE.FILE : FS.isLink(mode) ? FILETYPE.LINK : FS.isChrdev(mode) ? FILETYPE.CHAR : FILETYPE.UNKNOWN;
		const nanoseconds = time => BigInt(Math.round(Number(time))) * 1000000n;
		const writeStat = (ptr, stat) => {
			const v = view();
			v.setBigUint64(ptr, BigInt(stat.dev), true);
			v.setBigUint64(ptr + 8, BigInt(stat.ino), true);
			v.setUint8(ptr + 16, filetype(stat.mode));
			v.setBigUint64(ptr + 24, BigInt(stat.nlink), true);
			v.setBigUint64(ptr + 32, BigInt(stat.size), true);
			v.setBigUint64(ptr + 40, nanoseconds(stat.atime), true);
			v.setBigUint64(ptr + 48, nanoseconds(stat.mtime), true);
			v.setBigUint64(ptr + 56, nanoseconds(stat.ctime), true);
		};

		// Write a list of strings the way args_get and environ_get expect
		const strings = list => {
			const encoded = list.map(s => encoder.encode(`${s}\0`));
			return {
				sizes: (ptrCount, ptrSize) => {
					view().setUint32(ptrCount, encoded.length, true);
					view().setUint32(ptrSize, encoded.reduce((sum, s) => sum + s.length, 0), true);
				},
				get: (ptrList, ptrBuffer) => {
					for(const s of encoded) {
						view().setUint32(ptrList, ptrBuffer, true);
						bytes(ptrBuffer, s.length).set(s);
						ptrList += 4;
						ptrBuffer += s.length;
					}
				}
			};
		};
		const argv = strings([Module["thisProgram"], ...args]);
		const environ = strings([`PWD=${FS.cwd()}`, "HOME=/", "TMPDIR=/tmp"]);

		// Read or write a list of buffers, stopping at the first short one
		const iovecs = (ptr, count, ptrDone, fn) => {
			let done = 0;
			for(let i = 0; i < count; i++) {
				const buffer = view().getUint32(ptr + i * 8, true);
				const length = view().getUint32(ptr + i * 8 + 4, true);
				const n = fn(bytes(buffer, length), length, done);
				done += n;
				if(n < length)
					break;
			}
			view().setUint32(ptrDone, done, true);
		};

		const wasi = {
			args_sizes_get: argv.sizes,
			args_get: argv.get,
			environ_sizes_get: environ.sizes,
			environ_get: environ.get,
			proc_exit: code => { throw new Exit(code); },
			sched_yield: () => 0,
			random_get: (ptr, len) => {
				for(let i = 0; i < len; i += 65536)
					crypto.getRandomValues(bytes(ptr + i, Math.min(65536, len - i)));
			},
			clock_time_get: (id, precision, ptr) => {
				const ms = id === 0 ? Date.now() : performance.now();
				view().setBigUint64(ptr, BigInt(Math.round(ms * 1e6)), true);
			},
			// Only one thread, so a timer can only be waited out; files are always ready
			poll_oneoff: (ptrIn, ptrOut, count, ptrCount) => {
				const subs = [];
				for(let i = 0; i < count; i++) {
					const ptr = ptrIn + i * 48;
					const sub = { userdata: view().getBigUint64(ptr, true), type: view().getUint8(ptr + 8) };
					if(sub.type === 0) {
						const clock = view().getUint32(ptr + 16, true);
						const absolute = view().getUint16(ptr + 40, true) & 1;
						sub.wait = Number(view().getBigUint64(ptr + 24, true)) / 1e6;
						if(absolute)
							sub.wait -= clock === 0 ? Date.now() : performance.now();
					}
					subs.push(sub);
				}
				let ready = subs.filter(sub => sub.type !== 0);
				if(ready.length === 0) {
					const timer = subs.reduce((a, b) => a.wait <= b.wait ? a : b);
					const end = performance.now() + timer.wait;
					while(performance.now() < end);
					ready = [timer];
				}
				ready.forEach((sub, i) => {
					const ptr = ptrOut + i * 32;
					bytes(ptr, 32).fill(0);
					view().setBigUint64(ptr, sub.userdata, true);
					view().setUint8(ptr + 10, sub.type);
				});
				view().setUint32(ptrCount, ready.length, true);
			},

			fd_prestat_get: (fd, ptr) => {
				if(fd !== 3)
					return ERRNO.BADF;
				view().setUint32(ptr, 0, true);
				view().setUint32(ptr + 4, 1, true);
			},
			fd_prestat_dir_name: (fd, ptr) => {
				bytes(ptr, 1).set(encoder.encode("/"));
			},
			fd_fdstat_get: (fd, ptr) => {
				const { stream } = get(fd);
				bytes(ptr, 24).fill(0);
				view().setUint8(ptr, filetype(stream.node.mode));
				view().setUint16(ptr + 2, stream.flags & 0o2000 ? 1 : 0, true);
				view().setBigUint64(ptr + 8, 0xFFFFFFFFFFFFFFFFn, true);
				view().setBigUint64(ptr + 16, 0xFFFFFFFFFFFFFFFFn, true);
			},
			fd_fdstat_set_flags: () => 0,
			// Stdin is whatever the page provided, so don't report it as a terminal: Go tools
			// such as seqkit refuse to read "-" from one
			fd_filestat_get: (fd, ptr) => {
				writeStat(ptr, FS.fstat(get(fd).stream.fd));
				if(fd === 0)
					view().setUint8(ptr + 16, FILETYPE.UNKNOWN);
			},
			fd_filestat_set_size: (fd, size) => {
				FS.ftruncate(get(fd).stream.fd, Number(size));
			},
			fd_read: (fd, ptr, count, ptrDone) => {
				const { stream } = get(fd);
				iovecs(ptr, count, ptrDone, (buffer, length) => FS.read(stream, buffer, 0, length));
			},
			fd_pread: (fd, ptr, count, offset, ptrDone) => {
				const { stream } = get(fd);
				iovecs(ptr, count, ptrDone, (buffer, length, done) => FS.read(stream, buffer, 0, length, Number(offset) + done));
			},
			fd_write: (fd, ptr, count, ptrDone) => {
				const { stream } = get(fd);
				iovecs(ptr, count, ptrDone, (buffer, length) => FS.write(stream, buffer, 0, length));
			},
			fd_pwrite: (fd, ptr, count, offset, ptrDone) => {
				const { stream } = get(fd);
				iovecs(ptr, count, ptrDone, (buffer, length, done) => FS.write(stream, buffer, 0, length, Number(offset) + done));
			},
			fd_seek: (fd, offset, whence, ptr) => {
				const position = FS.llseek(get(fd).stream, Number(offset), whence);
				view().setBigUint64(ptr, BigInt(position), true);
			},
			fd_sync: () => 0,
			fd_close: fd => {
				const { stream } = get(fd);
				if(fd < 3)
					return;
				fds.delete(fd);
				FS.close(stream);
			},
			// A cookie is the index of the next entry; a full buffer tells the caller to ask again
			fd_readdir: (fd, ptr, len, cookie, ptrUsed) => {
				const file = get(fd);
				file.entries ??= FS.readdir(file.path).filter(name => name !== "." && name !== "..");
				let used = 0;
				for(let i = Number(cookie); i < file.entries.length && used < len; i++) {
					const name = encoder.encode(file.entries[i]);
					const stat = FS.lstat(PATH.join2(file.path, file.entries[i]));
					const entry = new Uint8Array(24 + name.length);
					const v = new DataView(entry.buffer);
					v.setBigUint64(0, BigInt(i + 1), true);
					v.setBigUint64(8, BigInt(stat.ino), true);
					v.setUint32(16, name.length, true);
					v.setUint8(20, filetype(stat.mode));
					entry.set(name, 24);
					const chunk = entry.subarray(0, len - used);
					bytes(ptr + used, chunk.length).set(chunk);
					used += chunk.length;
				}
				view().setUint32(ptrUsed, used, true);
			},

			path_open: (fd, dirflags, ptr, len, oflags, rights, rightsInheriting, fdflags, ptrFd) => {
				const path = resolve(fd, ptr, len);
				const read = rights & 2n, write = rights & 64n;
				let flags = write ? (read ? 2 : 1) : 0;
				if(oflags & 1) flags |= 0o100;       // O_CREAT
				if(oflags & 2) flags |= 0o200000;    // O_DIRECTORY
				if(oflags & 4) flags |= 0o200;       // O_EXCL
				if(oflags & 8) flags |= 0o1000;      // O_TRUNC
				if(fdflags & 1) flags |= 0o2000;     // O_APPEND
				if(!(dirflags & 1)) flags |= 0o400000;  // O_NOFOLLOW
				const stream = FS.open(path, flags, 0o666);
				fds.set(fdNext, { path, stream });
				view().setUint32(ptrFd, fdNext++, true);
			},
			path_filestat_get: (fd, flags, ptr, len, ptrStat) => {
				const path = resolve(fd, ptr, len);
				writeStat(ptrStat, flags & 1 ? FS.stat(path) : FS.lstat(path));
			},
			path_filestat_set_times: (fd, flags, ptr, len, atime, mtime) => {
				FS.utime(resolve(fd, ptr, len), Number(atime / 1000000n), Number(mtime / 1000000n));
			},
			path_create_directory: (fd, ptr, len) => {
				FS.mkdir(resolve(fd, ptr, len));
			},
			path_remove_directory: (fd, ptr, len) => {
				FS.rmdir(resolve(fd, ptr, len));
			},
			path_unlink_file: (fd, ptr, len) => {
				FS.unlink(resolve(fd, ptr, len));
			},
			path_rename: (fd, ptr, len, fdNew, ptrNew, lenNew) => {
				FS.rename(resolve(fd, ptr, len), resolve(fdNew, ptrNew, lenNew));
			},
			path_symlink: (ptrTarget, lenTarget, fd, ptr, len) => {
				FS.symlink(str(ptrTarget, lenTarget), resolve(fd, ptr, len));
			},
			path_readlink: (fd, ptr, len, ptrBuffer, lenBuffer, ptrUsed) => {
				const target = encoder.encode(FS.readlink(resolve(fd, ptr, len))).subarray(0, lenBuffer);
				bytes(ptrBuffer, target.length).set(target);
				view().setUint32(ptrUsed, target.length, true);
			}
		};

		// Anything else (sockets, hard links, ...) is not supported
		const imports = {};
		for(const { module, name } of WebAssembly.Module.imports(program)) {
			imports[module] ??= {};
			imports[module][name] = syscall(wasi[name] || (() => ERRNO.NOSYS));
		}

		try {
			const instance = new WebAssembly.Instance(program, imports);
			memory = instance.exports.memory;
			instance.exports._start();
			return 0;
		} catch(error) {
			if(error instanceof Exit)
				return error.code;
			err(`${Module["thisProgram"]}: ${error}`);
			return 1;
		} finally {
			for(const { stream } of fds.values())
				try { FS.close(stream); } catch(error) {}
		}
	}

	Module["callMain"] = (args = []) => run(args);
})();
