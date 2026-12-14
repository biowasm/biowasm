## Stands in for Nim's std/typedthreads, which doesn't compile without threads. The gzfast package
## imports it to read .gz files but, told to use one thread, never starts any

type Thread*[TArg] = object

proc createThread*[TArg](t: var Thread[TArg]; tp: proc (arg: TArg) {.thread, nimcall.}; param: TArg) =
  raise newException(ResourceExhaustedError, "WebAssembly builds have no threads")

proc joinThread*[TArg](t: Thread[TArg]) = discard
