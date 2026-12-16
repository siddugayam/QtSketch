# Downloads the EPAM Indigo 1.45.0 Windows x86_64 (MSVC) DLLs, C headers and licenses,
# and generates the MSVC import libraries that CMakeLists.txt's MSVC branch links.
#
#   DLLs + generated .lib files -> <repo>\indigo-libs-windows-x86_64\lib\windows-x86_64\
#   C headers + license files   -> <repo>\indigo\
#
# EPAM publishes only DLLs for Windows, so indigo.lib / indigo-inchi.lib /
# indigo-renderer.lib are built here from each DLL's export table
# (dumpbin /exports -> .def -> lib.exe /def:). Needs the MSVC build tools
# (Visual Studio 2022 or its Build Tools); they are located through vswhere when
# this is not run from a Developer prompt.
#
# Usage: powershell -ExecutionPolicy Bypass -File packaging\windows\fetch_indigo.ps1 [-Force]
param([switch]$Force)

$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

$Ver = if ($env:INDIGO_VERSION) { $env:INDIGO_VERSION } else { '1.45.0' }
$Root = (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$LibDir = Join-Path $Root 'indigo-libs-windows-x86_64\lib\windows-x86_64'
$Dest = Join-Path $Root 'indigo'
$UserAgent = 'QtSketch-fetch-indigo/1.0'

$Dlls = @('indigo.dll', 'indigo-inchi.dll', 'indigo-renderer.dll',
          'msvcp140.dll', 'vcruntime140.dll', 'vcruntime140_1.dll')
$ImportLibs = @('indigo', 'indigo-inchi', 'indigo-renderer')
$Headers = @('indigo/indigo.h', 'indigo-inchi/indigo-inchi.h', 'indigo-renderer/indigo-renderer.h')

$wanted = @($Dlls | ForEach-Object { Join-Path $LibDir $_ })
$wanted += $ImportLibs | ForEach-Object { Join-Path $LibDir "$_.lib" }
$wanted += $Headers | ForEach-Object { Join-Path $Dest "api\c\$_" }
$wanted += (Join-Path $Dest 'LICENSE'), (Join-Path $Dest 'LICENCE-InChI')
# The marker holds the version of the last run that finished. It is removed before any
# file is replaced and written last, so an interrupted run, or a run for another
# INDIGO_VERSION, is never taken for a complete one.
$Marker = Join-Path $LibDir 'indigo-version.txt'
$markedVer = $null
if (Test-Path -LiteralPath $Marker -PathType Leaf) { $markedVer = Get-Content -LiteralPath $Marker -TotalCount 1 }
$missing = @($wanted | Where-Object { -not (Test-Path -LiteralPath $_ -PathType Leaf) })
if (-not $Force -and $markedVer -eq $Ver -and $missing.Count -eq 0) {
    Write-Output "Indigo $Ver (windows-x86_64) already present in $LibDir (pass -Force to re-download)"
    exit 0
}

function Find-MsvcTool([string]$Name) {
    $cmd = Get-Command $Name -ErrorAction SilentlyContinue
    if ($cmd) { return $cmd.Source }
    $vswhere = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer\vswhere.exe'
    if (Test-Path -LiteralPath $vswhere) {
        $found = & $vswhere -latest -products * `
            -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 `
            -find "VC\Tools\MSVC\**\bin\Hostx64\x64\$Name" | Select-Object -Last 1
        if ($found) { return $found }
    }
    throw "$Name not found. Install the MSVC build tools, or run this from an 'x64 Native Tools' prompt."
}
$Dumpbin = Find-MsvcTool 'dumpbin.exe'
$LibExe = Find-MsvcTool 'lib.exe'

$Tmp = Join-Path ([IO.Path]::GetTempPath()) ("qtsketch-indigo-" + [Guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Force -Path $Tmp, $LibDir | Out-Null
Remove-Item -LiteralPath $Marker -ErrorAction SilentlyContinue
try {
    $meta = Invoke-RestMethod -Uri "https://pypi.org/pypi/epam.indigo/$Ver/json" -UserAgent $UserAgent -TimeoutSec 60
    $chosen = $meta.urls | Where-Object { $_.filename -like '*-win_amd64.whl' } | Select-Object -First 1
    if (-not $chosen) { throw "No Windows x86_64 wheel found for epam.indigo==$Ver" }
    if (-not $chosen.url.StartsWith('https://')) { throw "Refusing non-HTTPS wheel URL: $($chosen.url)" }
    $expected = $chosen.digests.sha256
    if (-not $expected) { throw "PyPI lists no SHA-256 for $($chosen.filename)" }

    # A wheel is a zip archive; Expand-Archive only accepts the .zip extension.
    $whl = Join-Path $Tmp 'indigo-wheel.zip'
    Invoke-WebRequest -Uri $chosen.url -OutFile $whl -UserAgent $UserAgent -UseBasicParsing -TimeoutSec 300
    $actual = (Get-FileHash -LiteralPath $whl -Algorithm SHA256).Hash.ToLowerInvariant()
    if ($actual -ne $expected.ToLowerInvariant()) {
        throw "SHA-256 mismatch for $($chosen.filename): $actual != $expected"
    }

    $unpacked = Join-Path $Tmp 'wheel'
    Expand-Archive -LiteralPath $whl -DestinationPath $unpacked
    $srcLib = Join-Path $unpacked 'indigo\lib\windows-x86_64'
    foreach ($dll in $Dlls) {
        $src = Join-Path $srcLib $dll
        if (-not (Test-Path -LiteralPath $src -PathType Leaf)) { throw "$dll not found inside $($chosen.filename)" }
        Copy-Item -LiteralPath $src -Destination (Join-Path $LibDir $dll) -Force
    }

    # Import libraries. Only the C API (indigo* names) is exported to the linker; the
    # DLLs also export C++ internals and bundled third-party symbols that the app never
    # calls. A name already provided by an earlier DLL is skipped, so every symbol
    # resolves to exactly one DLL.
    $seen = New-Object 'System.Collections.Generic.HashSet[string]'
    foreach ($name in $ImportLibs) {
        $dll = Join-Path $LibDir "$name.dll"
        $dump = & $Dumpbin /nologo /exports $dll
        if ($LASTEXITCODE -ne 0) { throw "dumpbin /exports failed for $name.dll" }
        $symbols = @()
        foreach ($line in $dump) {
            if ($line -match '^\s+\d+\s+[0-9A-Fa-f]+\s+[0-9A-Fa-f]{8}\s+(indigo[A-Za-z0-9_]*)(\s+=.*)?\s*$') {
                if ($seen.Add($Matches[1])) { $symbols += $Matches[1] }
            }
        }
        if ($symbols.Count -eq 0) { throw "No indigo* exports found in $name.dll" }
        $def = Join-Path $Tmp "$name.def"
        Set-Content -LiteralPath $def -Encoding ASCII -Value (@("LIBRARY `"$name.dll`"", 'EXPORTS') + ($symbols | ForEach-Object { "    $_" }))
        & $LibExe /nologo "/def:$def" /machine:x64 "/out:$(Join-Path $LibDir "$name.lib")" | Out-Host
        if ($LASTEXITCODE -ne 0) { throw "lib.exe failed for $name.lib" }
        Remove-Item -LiteralPath (Join-Path $LibDir "$name.exp") -ErrorAction SilentlyContinue
        Write-Output "$name.lib: $($symbols.Count) symbols"
    }

    function Get-RawFile([string]$Url, [string]$Target) {
        New-Item -ItemType Directory -Force -Path (Split-Path -Parent $Target) | Out-Null
        $part = "$Target.part"
        Remove-Item -LiteralPath $part -ErrorAction SilentlyContinue
        Invoke-WebRequest -Uri $Url -OutFile $part -UserAgent $UserAgent -UseBasicParsing -TimeoutSec 120
        Move-Item -LiteralPath $part -Destination $Target -Force
    }
    $Raw = "https://raw.githubusercontent.com/epam/Indigo/indigo-$Ver"
    foreach ($h in $Headers) {
        Get-RawFile "$Raw/api/c/$h" (Join-Path $Dest ("api\c\" + $h.Replace('/', '\')))
    }
    Get-RawFile "$Raw/LICENSE" (Join-Path $Dest 'LICENSE')
    Get-RawFile "$Raw/third_party/inchi/LICENCE" (Join-Path $Dest 'LICENCE-InChI')
    Set-Content -LiteralPath $Marker -Encoding ASCII -Value $Ver
}
finally {
    Remove-Item -LiteralPath $Tmp -Recurse -Force -ErrorAction SilentlyContinue
}
Get-ChildItem -LiteralPath $LibDir | ForEach-Object { $_.Name }
