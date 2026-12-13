# make-token.ps1
# Run once on your own PC. Locks your Claude token with a password
# and writes token.enc next to this script. Upload token.enc to GitHub.
$ErrorActionPreference = 'Stop'

function Get-Plain($sec) {
    $b = [Runtime.InteropServices.Marshal]::SecureStringToBSTR($sec)
    try { [Runtime.InteropServices.Marshal]::PtrToStringBSTR($b) }
    finally { [Runtime.InteropServices.Marshal]::ZeroFreeBSTR($b) }
}

function Get-Key($pw, [byte[]]$salt) {
    $kdf = New-Object Security.Cryptography.Rfc2898DeriveBytes($pw, $salt, 600000, [Security.Cryptography.HashAlgorithmName]::SHA256)
    $kdf.GetBytes(32)
}

function Unprotect-Token([byte[]]$blob, $pw) {
    $salt = [byte[]]$blob[0..15]
    $iv   = [byte[]]$blob[16..31]
    $ct   = [byte[]]$blob[32..($blob.Length - 1)]
    $aes = [Security.Cryptography.Aes]::Create()
    $aes.Key = Get-Key $pw $salt
    $aes.IV  = $iv
    $pt = $aes.CreateDecryptor().TransformFinalBlock($ct, 0, $ct.Length)
    $s = [Text.Encoding]::UTF8.GetString($pt)
    if ($s.StartsWith('CCTOK:')) { return $s.Substring(6) }
    return $null
}

$out = Join-Path $PSScriptRoot 'token.enc'
if (Test-Path $out) {
    Write-Host "token.enc already exists here. Delete it first if you want a new one." -ForegroundColor Yellow
    exit 1
}

$tok = (Get-Plain (Read-Host 'Paste your Claude token' -AsSecureString)).Trim()
if ($tok.Length -lt 20) { Write-Host 'That does not look like a token.' -ForegroundColor Red; exit 1 }

$p1 = Get-Plain (Read-Host 'Choose a password (12+ characters)' -AsSecureString)
$p2 = Get-Plain (Read-Host 'Type the password again' -AsSecureString)
if ($p1 -ne $p2)      { Write-Host 'Passwords do not match.' -ForegroundColor Red; exit 1 }
if ($p1.Length -lt 12) { Write-Host 'Too short. Use at least 12 characters.' -ForegroundColor Red; exit 1 }

$rng  = [Security.Cryptography.RandomNumberGenerator]::Create()
$salt = New-Object byte[] 16; $rng.GetBytes($salt)
$iv   = New-Object byte[] 16; $rng.GetBytes($iv)

$aes = [Security.Cryptography.Aes]::Create()
$aes.Key = Get-Key $p1 $salt
$aes.IV  = $iv
$pt = [Text.Encoding]::UTF8.GetBytes('CCTOK:' + $tok)
$ct = $aes.CreateEncryptor().TransformFinalBlock($pt, 0, $pt.Length)

$blob = New-Object byte[] (32 + $ct.Length)
[Array]::Copy($salt, 0, $blob, 0, 16)
[Array]::Copy($iv, 0, $blob, 16, 16)
[Array]::Copy($ct, 0, $blob, 32, $ct.Length)

# Self-test: unlock it again before saving.
if ((Unprotect-Token $blob $p1) -ne $tok) { Write-Host 'Self-test failed. Nothing saved.' -ForegroundColor Red; exit 1 }

[IO.File]::WriteAllText($out, [Convert]::ToBase64String($blob))
Write-Host "Self-test passed. Saved: $out" -ForegroundColor Green
