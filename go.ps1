# go.ps1
# Start Claude Code on any PC with one password. Nothing about you is left behind.
# Run from CMD (put your Drive file ID in place of FILEID):
#   powershell -c "$d='FILEID';irm https://raw.githubusercontent.com/rezwanjaher/cc_setup_remote/main/go.ps1|iex"
# If $d is not set, the script asks for the Drive link.
$ErrorActionPreference = 'Stop'
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

function Get-Plain($sec) {
    $b = [Runtime.InteropServices.Marshal]::SecureStringToBSTR($sec)
    try { [Runtime.InteropServices.Marshal]::PtrToStringBSTR($b) }
    finally { [Runtime.InteropServices.Marshal]::ZeroFreeBSTR($b) }
}

function Unprotect-Token([byte[]]$blob, $pw) {
    $salt = [byte[]]$blob[0..15]
    $iv   = [byte[]]$blob[16..31]
    $ct   = [byte[]]$blob[32..($blob.Length - 1)]
    $kdf = New-Object Security.Cryptography.Rfc2898DeriveBytes($pw, $salt, 600000, [Security.Cryptography.HashAlgorithmName]::SHA256)
    $aes = [Security.Cryptography.Aes]::Create()
    $aes.Key = $kdf.GetBytes(32)
    $aes.IV  = $iv
    $pt = $aes.CreateDecryptor().TransformFinalBlock($ct, 0, $ct.Length)
    $s = [Text.Encoding]::UTF8.GetString($pt)
    if ($s.StartsWith('CCTOK:')) { return $s.Substring(6) }
    return $null
}

# Get the locked token from Google Drive. Nothing is written to disk.
if (-not $d) { $d = Read-Host 'Google Drive link to token.enc' }
$m = [regex]::Match($d, '[-\w]{25,}')
if (-not $m.Success) { Write-Host 'Could not find a Drive file ID in that.' -ForegroundColor Red; return }
$r = Invoke-WebRequest -UseBasicParsing "https://drive.google.com/uc?export=download&id=$($m.Value)"
$text = if ($r.Content -is [byte[]]) { [Text.Encoding]::UTF8.GetString($r.Content) } else { [string]$r.Content }
try { $blob = [Convert]::FromBase64String($text.Trim()) }
catch { Write-Host 'Could not read token.enc. Is the Drive file shared as "Anyone with the link"?' -ForegroundColor Red; return }

# Use a throwaway settings folder, so this PC's own Claude settings (if any) are never touched.
$cfg = Join-Path $env:TEMP ('cc-' + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $cfg | Out-Null
$env:CLAUDE_CONFIG_DIR = $cfg

# Find Claude Code, or install it.
$installedByUs = $false
$exe = "$env:USERPROFILE\.local\bin\claude.exe"
$found = Get-Command claude -ErrorAction SilentlyContinue
if ($found) { $exe = $found.Source }
elseif (-not (Test-Path $exe)) {
    Write-Host 'Installing Claude Code (takes a minute, no progress shown)...'
    powershell -NoProfile -ExecutionPolicy Bypass -Command "irm https://claude.ai/install.ps1 | iex"
    if (-not (Test-Path $exe)) { Write-Host 'Install failed.' -ForegroundColor Red; Remove-Item -Recurse -Force $cfg; return }
    $installedByUs = $true
}

# Unlock the token. It stays in memory only.
$tok = $null
for ($i = 1; $i -le 3 -and -not $tok; $i++) {
    $pw = Get-Plain (Read-Host 'Password' -AsSecureString)
    try { $tok = Unprotect-Token $blob $pw } catch { $tok = $null }
    if (-not $tok) { Write-Host 'Wrong password.' -ForegroundColor Red }
}
if (-not $tok) { Remove-Item -Recurse -Force $cfg; return }

$env:CLAUDE_CODE_OAUTH_TOKEN = $tok
$tok = $null; $pw = $null; $d = $null
Write-Host 'Unlocked. Type /exit when done so the cleanup runs.' -ForegroundColor Green

try { & $exe }
finally {
    Remove-Item Env:CLAUDE_CODE_OAUTH_TOKEN -ErrorAction SilentlyContinue
    Remove-Item Env:CLAUDE_CONFIG_DIR -ErrorAction SilentlyContinue
    Remove-Item -Recurse -Force $cfg -ErrorAction SilentlyContinue
    if ($installedByUs) {
        $a = Read-Host 'Remove Claude Code from this PC too? (y/n)'
        if ($a -eq 'y') {
            Remove-Item -Force "$env:USERPROFILE\.local\bin\claude.exe" -ErrorAction SilentlyContinue
            Remove-Item -Recurse -Force "$env:USERPROFILE\.local\share\claude" -ErrorAction SilentlyContinue
        }
    }
    Write-Host 'Cleaned up. You can close this window.' -ForegroundColor Green
}
