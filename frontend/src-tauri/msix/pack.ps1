# Builds Wavenum.msix for the Microsoft Store from the release build. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
# Run from frontend after `npx tauri build`. Identity values come from Partner Center > Product identity.
param(
  [Parameter(Mandatory)] [string]$IdentityName,      # e.g. 12345KishanTiwari.Wavenum
  [Parameter(Mandatory)] [string]$Publisher,         # e.g. CN=XXXXXXXX-XXXX-XXXX-XXXX-XXXXXXXXXXXX
  [string]$PublisherDisplay = 'Kishan Tiwari',
  [string]$MakeAppx = 'makeappx.exe'
)
$ErrorActionPreference = 'Stop'
$here = $PSScriptRoot
$rel = Join-Path $here '..\..\..\target\release'
$ver = (Get-Content (Join-Path $here '..\tauri.conf.json') -Raw | ConvertFrom-Json).version + '.0'  # MSIX needs a.b.c.0
$stage = Join-Path $rel 'msix-stage'
if (Test-Path $stage) { Remove-Item $stage -Recurse -Force }
New-Item -ItemType Directory "$stage\assets" | Out-Null
Copy-Item "$rel\wavenum.exe", "$rel\WebView2Loader.dll" $stage  # the exe will not start without the loader
Copy-Item "$rel\library", "$rel\examples" $stage -Recurse
foreach ($n in 'StoreLogo', 'Square44x44Logo', 'Square71x71Logo', 'Square150x150Logo') {
  Copy-Item (Join-Path $here "..\icons\$n.png") "$stage\assets\"
}
(Get-Content (Join-Path $here 'AppxManifest.xml') -Raw).
  Replace('{{IDENTITY_NAME}}', $IdentityName).Replace('{{PUBLISHER}}', $Publisher).
  Replace('{{PUBLISHER_DISPLAY}}', $PublisherDisplay).Replace('{{VERSION}}', $ver) |
  Set-Content "$stage\AppxManifest.xml" -Encoding utf8
$out = Join-Path $here "..\..\..\Wavenum_${ver}_x64.msix"
& $MakeAppx pack /d $stage /p $out /o
if ($LASTEXITCODE) { throw "makeappx failed ($LASTEXITCODE)" }
Write-Host "Built $out (unsigned; the Store signs it)"
