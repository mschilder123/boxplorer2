# boxplorer2 Build Instructions

## Windows (Default)

Build using `nmake` with `Makefile.win` (not `MSBuild`) from a Visual Studio x64 developer environment:

```powershell
cmd.exe /c "`"C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat`" && nmake -f Makefile.win"
```

- To build only the main executable: `nmake -f Makefile.win boxplorer2.exe`
- To clean build artifacts: `nmake -f Makefile.win clean`
- Do not use `MSBuild` / `VisualC\boxplorer2\boxplorer2.vcxproj` unless explicitly requested.

## Linux / macOS

- Linux: `make -f Makefile.linux`
- macOS: `make -f Makefile.osx`
