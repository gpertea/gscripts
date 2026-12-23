# PowerShell 7. Keep transcript bytes out of shell commands and preserve UTF-8.
[CmdletBinding()]
param(
    [Parameter(Mandatory)][ValidatePattern('\A[A-Za-z0-9][A-Za-z0-9_.-]*(?::[1-9][0-9]{0,4})?\z')]
    [string]$Target,
    [ValidateSet('Status','Copy','Paste','Submit')][string]$Mode = 'Paste',
    [ValidatePattern('\A0x[0-9a-fA-F]{1,8}\z')][string]$Window,
    [string]$Text
)

$ErrorActionPreference = 'Stop'
if ($Mode -in 'Paste','Submit' -and !$Window) { throw 'Use -Mode Status first and supply -Window.' }
if ($Mode -ne 'Status' -and [string]::IsNullOrWhiteSpace($Text)) { throw 'Missing text.' }
if ($Mode -eq 'Status' -and $Text) { throw 'Status takes no text.' }

$start = [Diagnostics.ProcessStartInfo]::new('C:\Prog\msys2\usr\bin\bash.exe')
$start.UseShellExecute = $false
$start.RedirectStandardInput = $true
$start.Environment['MSYSTEM'] = 'UCRT64'
$start.Environment['MSYSTEM_PREFIX'] = '/ucrt64'
$start.Environment['CHERE_INVOKING'] = '1'
$start.ArgumentList.Add('-lc')
$start.ArgumentList.Add('exec "$HOME/gscripts/vnc-send" "$@"')
$start.ArgumentList.Add('vnc-send')
if ($Mode -ne 'Paste') { $start.ArgumentList.Add('--' + $Mode.ToLowerInvariant()) }
if ($Window) {
    $start.ArgumentList.Add('--window')
    $start.ArgumentList.Add($Window)
}
$start.ArgumentList.Add($Target)
$start.StandardInputEncoding = [Text.UTF8Encoding]::new($false)
$process = [Diagnostics.Process]::Start($start)
try {
    $process.StandardInput.Write($Text)
    $process.StandardInput.Close()
    $process.WaitForExit()
    if ($process.ExitCode) { throw "vnc-send exited with code $($process.ExitCode)" }
} finally {
    $process.Dispose()
}
