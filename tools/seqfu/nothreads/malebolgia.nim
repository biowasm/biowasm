## Stands in for the malebolgia package, since WebAssembly builds have no threads:
## a spawned call runs right away, on the calling thread

const ThreadPoolSize* = 1

type Master* = object

proc createMaster*(): Master = Master()

template awaitAll*(master: var Master; body: untyped) = body

template spawn*(master: var Master; call: untyped) = call
