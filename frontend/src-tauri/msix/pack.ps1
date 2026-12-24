# Builds Wavenum.msix for the Microsoft Store from the release build. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
# Run from frontend after `npx tauri build`. For ARM64 pass -Arch arm64 -ExeDir with the program built by the workflow
# "Desktop builds"; with both packages made, -Bundle joins them into one .msixbundle for the Store. Identity values come from Partner Center > Product identity.
param(
  [Parameter(Mandatory)] [string]$IdentityName,      # e.g. 12345KishanTiwari.Wavenum
  [Parameter(Mandatory)] [string]$Publisher,         # e.g. CN=XXXXXXXX-XXXX-XXXX-XXXX-XXXXXXXXXXXX
  [string]$PublisherDisplay = 'Kishan Tiwari',
  [string]$MakeAppx = 'makeappx.exe',
  [ValidateSet('x64', 'arm64')] [string]$Arch = 'x64',
  [string]$ExeDir,
  [switch]$Bundle
)
$ErrorActionPreference = 'Stop'
$here = $PSScriptRoot
$rel = Join-Path $here '..\..\..\target\release'
$ver = (Get-Content (Join-Path $here '..\tauri.conf.json') -Raw | ConvertFrom-Json).version + '.0'  # MSIX needs a.b.c.0
$root = (Resolve-Path (Join-Path $here '..\..\..')).Path
if (-not $ExeDir) { $ExeDir = $rel }
$stage = Join-Path $rel 'msix-stage'
if (Test-Path $stage) { Remove-Item $stage -Recurse -Force }
New-Item -ItemType Directory "$stage\assets" | Out-Null
Copy-Item "$ExeDir\wavenum.exe" $stage
if (Test-Path "$ExeDir\WebView2Loader.dll") { Copy-Item "$ExeDir\WebView2Loader.dll" $stage }  # a GNU build does not start without it; MSVC builds contain it
Copy-Item "$rel\library", "$rel\examples" $stage -Recurse
Remove-Item "$stage\library\user_*", "$stage\library\jaxa_*"  # private or licence-restricted: never in a package
foreach ($n in 'StoreLogo', 'Square44x44Logo', 'Square71x71Logo', 'Square150x150Logo') {
  Copy-Item (Join-Path $here "..\icons\$n.png") "$stage\assets\"
}
(Get-Content (Join-Path $here 'AppxManifest.xml') -Raw).
  Replace('{{IDENTITY_NAME}}', $IdentityName).Replace('{{PUBLISHER}}', $Publisher).
  Replace('{{PUBLISHER_DISPLAY}}', $PublisherDisplay).Replace('{{VERSION}}', $ver).Replace('{{ARCH}}', $Arch) |
  Set-Content "$stage\AppxManifest.xml" -Encoding utf8
$out = Join-Path $root "Wavenum_${ver}_$Arch.msix"
& $MakeAppx pack /d $stage /p $out /o
if ($LASTEXITCODE) { throw "makeappx failed ($LASTEXITCODE)" }
Write-Host "Built $out (unsigned; the Store signs it)"
if ($Bundle) {
  $in = Join-Path $rel 'msix-bundle'
  if (Test-Path $in) { Remove-Item $in -Recurse -Force }
  New-Item -ItemType Directory $in | Out-Null
  Copy-Item "$root\Wavenum_${ver}_x64.msix", "$root\Wavenum_${ver}_arm64.msix" $in
  $all = Join-Path $root "Wavenum_$ver.msixbundle"
  & $MakeAppx bundle /d $in /p $all /bv $ver /o
  if ($LASTEXITCODE) { throw "makeappx bundle failed ($LASTEXITCODE)" }
  Write-Host "Built $all"
}
