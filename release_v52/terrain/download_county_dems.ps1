# Downloads the 2025 post-Helene 3.125-ft county DEMs (zip) from the state site in 400 MB parts, 12 at a time, then joins the parts.
# Source page: https://sdd.nc.gov/DEM03. Writes only to Raw\DEM\SDD_QL1_2025_CountyRasters.
# The data folder comes from helene_settings.json in the repository folder; a relative one starts there.
param($DataRoot = "")
$repo = Split-Path (Split-Path $PSScriptRoot)
if (-not $DataRoot) { $DataRoot = (Get-Content (Join-Path $repo "helene_settings.json") -Raw | ConvertFrom-Json).data_root }
if (-not [IO.Path]::IsPathRooted($DataRoot)) { $DataRoot = [IO.Path]::GetFullPath((Join-Path $repo $DataRoot)) }
$o = "$DataRoot\Raw\DEM\SDD_QL1_2025_CountyRasters"; $u = 'https://sdd.nc.gov/downloads/public/DEMMosaicsbyCounty/DEM03_CountywideRasters'
$P = 400MB; $cfg = "$o\curl_parts.txt"; $S = [ordered]@{}; $L = @()
foreach ($c in 'Macon','Swain','Madison','Transylvania','Henderson','Buncombe') {
  $n = "${c}_2025_QL1_03ft_CountywideRaster.zip"; New-Item -ItemType Directory -Force "$o\$c\parts" | Out-Null
  $h = curl.exe -sSI --retry 5 "$u/$n"; $len = [int64](($h | ? { $_ -match '^content-length:' }) -replace '\D', ''); $S[$c] = $len
  for ($i = 0; $i * $P -lt $len; $i++) {
    $a = $i * $P; $b = [Math]::Min([int64]($a + $P), [int64]$len) - 1; $f = "$o\$c\parts\{0:d3}" -f $i
    if ((Test-Path $f) -and (Get-Item $f).Length -eq $b - $a + 1) { continue }
    $L += "url = `"$u/$n`"", "range = ${a}-${b}", ('output = "' + ($f -replace '\\', '/') + '"'), 'next', 'fail', 'silent', 'show-error', 'location', 'retry = 8', 'retry-delay = 5'
  }
}
if ($L.Count) {
  $L = @('fail', 'silent', 'show-error', 'location', 'retry = 8', 'retry-delay = 5') + $L[0..($L.Count - 8)]
  [IO.File]::WriteAllLines($cfg, $L); curl.exe --parallel --parallel-immediate --parallel-max 12 --config $cfg; "curl exit $LASTEXITCODE"
}
foreach ($c in $S.Keys) {
  $z = "$o\$c\${c}_2025_QL1_03ft_CountywideRaster.zip"; $ps = Get-ChildItem "$o\$c\parts" | sort Name; $sum = ($ps | measure Length -Sum).Sum
  if ($sum -ne $S[$c]) { "$c INCOMPLETE $sum of $($S[$c])"; continue }
  $w = [IO.File]::Create($z); foreach ($p in $ps) { $r = [IO.File]::OpenRead($p.FullName); $r.CopyTo($w, 8MB); $r.Close() }; $w.Close()
  if ((Get-Item $z).Length -eq $S[$c]) { $ps | Remove-Item; "$c joined $($S[$c])" }
}
