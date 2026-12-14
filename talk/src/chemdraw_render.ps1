param([string]$in,[string]$out,[string]$mime="text/xml")
$a=New-Object -ComObject ChemDraw_x64.Application
$d=$a.Documents.Add()
try { $d.Objects.Clear() } catch { Write-Output "clear failed: $_" }
if ($mime -eq "text/xml") { $data=[System.IO.File]::ReadAllText($in) } else { $data=[Convert]::ToBase64String([System.IO.File]::ReadAllBytes($in)) }
try { $d.Objects.Data($mime)=$data } catch { Write-Output "data-set failed: $_" }
try { $d.SaveAs($out); Write-Output "saved" } catch { Write-Output "save failed: $_" }
$d.Close($false)
