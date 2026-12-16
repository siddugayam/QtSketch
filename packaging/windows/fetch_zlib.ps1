# Downloads the zlib 1.3.1 source into <repo>\zlib\ and builds the static library with
# MSVC into <repo>\zlib\build_msvc\, the layout CMakeLists.txt's vendored-zlib fallback
# expects when find_package(ZLIB) finds nothing (zlib is used by the mzML gzip codec).
# The source archive is checked against a pinned SHA-256 before it is unpacked.
#
# Usage: powershell -ExecutionPolicy Bypass -File packaging\windows\fetch_zlib.ps1 [-Force]
param([switch]$Force)

$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

$Ver = '1.3.1'
$Sha256 = '9a93b2b7dfdac77ceba5a558a580e74667dd6fede4585b91eefb60f03b72df23'
$Url = "https://github.com/madler/zlib/releases/download/v$Ver/zlib-$Ver.tar.gz"

$Root = (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$Dest = Join-Path $Root 'zlib'
$Build = Join-Path $Dest 'build_msvc'

function Find-ZlibLib {
    foreach ($rel in 'Release\zlibstatic.lib', 'zlibstatic.lib') {
        $p = Join-Path $Build $rel
        if (Test-Path -LiteralPath $p -PathType Leaf) { return $p }
    }
    return $null
}

if (-not $Force -and (Test-Path -LiteralPath (Join-Path $Dest 'zlib.h')) -and (Find-ZlibLib)) {
    Write-Output "zlib $Ver already built in $Build (pass -Force to rebuild)"
    exit 0
}

$Tmp = Join-Path ([IO.Path]::GetTempPath()) ("qtsketch-zlib-" + [Guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Force -Path $Tmp | Out-Null
try {
    $archive = Join-Path $Tmp "zlib-$Ver.tar.gz"
    Invoke-WebRequest -Uri $Url -OutFile $archive -UserAgent 'QtSketch-fetch-zlib/1.0' -UseBasicParsing -TimeoutSec 300
    $actual = (Get-FileHash -LiteralPath $archive -Algorithm SHA256).Hash.ToLowerInvariant()
    if ($actual -ne $Sha256) { throw "SHA-256 mismatch for zlib-$Ver.tar.gz: $actual != $Sha256" }

    # tar.exe (bsdtar) ships with Windows 10 1803 and later. Call it by full path so a
    # GNU tar earlier on PATH (Git for Windows) cannot misread the drive-letter paths.
    $tar = Join-Path $env:SystemRoot 'System32\tar.exe'
    & $tar -xzf $archive -C $Tmp
    if ($LASTEXITCODE -ne 0) { throw 'tar failed to unpack the zlib archive' }

    if (Test-Path -LiteralPath $Dest) { Remove-Item -LiteralPath $Dest -Recurse -Force }
    # Copy, not move: the temp folder and the repository can be on different drives.
    Copy-Item -LiteralPath (Join-Path $Tmp "zlib-$Ver") -Destination $Dest -Recurse
}
finally {
    Remove-Item -LiteralPath $Tmp -Recurse -Force -ErrorAction SilentlyContinue
}

& cmake -S $Dest -B $Build -DCMAKE_BUILD_TYPE=Release -DZLIB_BUILD_EXAMPLES=OFF
if ($LASTEXITCODE -ne 0) { throw 'zlib configure failed' }
& cmake --build $Build --config Release --target zlibstatic
if ($LASTEXITCODE -ne 0) { throw 'zlib build failed' }

$lib = Find-ZlibLib
if (-not $lib) { throw "zlibstatic.lib was not produced under $Build" }
Write-Output "zlib ${Ver}: $lib"
