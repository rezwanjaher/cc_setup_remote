# cc_setup_remote

Start Claude Code from CMD on any Windows PC with one line and one password.
No browser, no login, nothing left behind.

## How it works

- `go.ps1` (this repo, public): installs Claude Code if needed, unlocks the token, starts Claude, cleans up on `/exit`.
- `token.enc` (Google Drive, "Anyone with the link"): your Claude token, locked with your password (AES-256, PBKDF2-SHA256, 600k rounds).
- The token is never stored in this repo. `.gitignore` blocks it.

## Use on any PC (CMD)

```
powershell -c "$d='FILEID';irm https://raw.githubusercontent.com/rezwanjaher/cc_setup_remote/main/go.ps1|iex"
```

Replace `FILEID` with the Drive file ID (or leave `$d=...;` out and paste the Drive link when asked).
Type `/exit` when done. Closing the window skips the cleanup.

## One-time setup (own PC)

1. `"%USERPROFILE%\.local\bin\claude.exe" setup-token` and copy the token.
2. `powershell -ExecutionPolicy Bypass -File make-token.ps1` and paste the token, choose a password.
3. Upload the new `token.enc` to Google Drive, share as "Anyone with the link".
4. Delete any plain-text copy of the token.

Use a strong password (4 or 5 random words). It is the only lock on `token.enc`.
