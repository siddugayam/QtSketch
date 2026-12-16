# Windows build (MSVC)

These scripts prepare the two third-party pieces that the MSVC branch of `CMakeLists.txt` expects, so that a clean checkout can be configured, built and tested with Visual Studio 2022 (or its Build Tools) and a Qt 6 MSVC kit. They are what the `windows-x86_64` job in [`.github/workflows/release.yml`](../../.github/workflows/release.yml) runs on every pull request. The job builds and tests only; it does not produce an installer.

| Script | What it does |
| --- | --- |
| `fetch_indigo.ps1` | Downloads the EPAM Indigo 1.45.0 `win_amd64` wheel from PyPI, checks its SHA-256 against the value PyPI publishes, copies the DLLs into `indigo-libs-windows-x86_64\lib\windows-x86_64\`, generates `indigo.lib`, `indigo-inchi.lib` and `indigo-renderer.lib` from the DLL export tables (`dumpbin /exports`, then `lib.exe /def:`), and places the C headers and license files in `indigo\`. |
| `fetch_zlib.ps1` | Downloads the zlib 1.3.1 source, checks it against a pinned SHA-256, and builds `zlibstatic.lib` into `zlib\build_msvc\`. |

Both scripts do nothing when their output is already present; pass `-Force` to run them again. `fetch_indigo.ps1` records the version it fetched in `indigo-version.txt` beside the DLLs, and runs again by itself when that file is missing or names another version, for example after an interrupted run. Imago is not built for MSVC, so the app is built with the stub `ImagoService`.

## Build and test

Open "x64 Native Tools Command Prompt for VS 2022", type `powershell`, and run these in the repository root:

```powershell
powershell -ExecutionPolicy Bypass -File packaging\windows\fetch_indigo.ps1
powershell -ExecutionPolicy Bypass -File packaging\windows\fetch_zlib.ps1

$qt = "C:\Qt\6.8.3\msvc2022_64"
cmake -S . -B build_win -G Ninja -DCMAKE_CXX_COMPILER=cl "-DCMAKE_PREFIX_PATH=$qt" -DCMAKE_BUILD_TYPE=Release
cmake --build build_win

$env:PATH = "$qt\bin;$env:PATH"
$env:QT_QPA_PLATFORM = "offscreen"
$env:QT_QPA_FONTDIR = "$env:SystemRoot\Fonts"
ctest --test-dir build_win --output-on-failure
```

The build copies the Indigo and Qt DLLs next to `sketch.exe`. The Qt `bin` directory is added to `PATH` for the tests because `Qt6Test.dll` is used by some test programs but not by the app, so `windeployqt` does not copy it. `QT_QPA_FONTDIR` is needed because Qt's offscreen platform plugin on Windows loads fonts only from that directory; without it the font list is empty and the font tests fail.
