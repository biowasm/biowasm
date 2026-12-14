## For bin/nim-main.c: an unhandled exception ends a command with Nim still in "error mode", where
## every later call returns right away. Nim switches error mode off for as long as a proc that
## handles exceptions but raises none is running, so this runs the tool's main module from one

proc NimMainModule() {.importc, nimcall.}

proc nimRun() {.exportc, cdecl.} =
  try:
    NimMainModule()
  except CatchableError:
    discard
