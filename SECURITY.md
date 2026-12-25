# Security Policy

## Local-First Security Architecture

SeqClone is designed for researchers working with unpublished protein/antibody sequences, cloning constructs, and synthesis order lists:

1. **Loopback-Only Local Server**: FastAPI binds strictly to `127.0.0.1`, enforces `TrustedHostMiddleware` (`127.0.0.1` / `localhost`), and disallows cross-origin browser access via an empty CORS origin allowlist to mitigate DNS rebinding and cross-site request attacks.
2. **Header-Only Constant-Time Session Authentication**: Every `/api/*` data and compute endpoint (except minimal `/api/health`) requires a random per-process session token sent exclusively via the `X-SeqClone-Token` header (never query strings) and verified in constant time via `secrets.compare_digest`. The token embedded in the served HTML `<meta>` tag is HTML-escaped.
3. **Per-Tab Session Isolation**: Browser tabs send a per-tab `X-SeqClone-Session` identifier routed through a thread-safe LRU session pool, preventing concurrent tabs from overwriting one another's MSA, cloning batch, or plate order state.
4. **Air-Gapped Offline Mode & Zero Credential Persistence**: All MSA, antibody numbering, primer design, cloning, SnapGene `.dna` import, and plate layout calculations execute 100% locally. Outbound network calls occur **only** if a user explicitly triggers a live Twist/IDT complexity API pre-check (`dry_run=False`) with a runtime-supplied OAuth Bearer token (never persisted to disk), and are hard-blocked whenever `--offline` or `SEQCLONE_OFFLINE=1` is set.
5. **Input & Output Path Hardening**:
   - MCP file inputs (`_read_safe_fasta_input`) reject Windows extended device and UNC network prefixes (`\\?\`, `\\.\`, `\\`, `//`) **prior to** any `Path.exists()`/`stat()` call to prevent outbound SMB probes, and block hidden dotfiles/dot-directories, non-sequence file extensions, and protected OS/credential directories.
   - All file exports validate output directories and enforce strict `[A-Za-z0-9][A-Za-z0-9._-]*` stems with resolved parent-containment checks (`safe_child_path`) to prevent path traversal (`../`).
6. **XML & Binary Parsing Hardening**: The clean-room MIT SnapGene `.dna` TLV parser rejects `<!DOCTYPE` and `<!ENTITY` declarations prior to XML parsing (blocking XXE and Billion Laughs attacks), enforces packet length bounds, and validates strict ASCII DNA bytes.
7. **Spreadsheet Formula-Injection Neutralization**: Exported Twist/IDT order CSV cells neutralize leading formula characters (`=`, `+`, `-`, `@`, `\t`, `\r`).
8. **MCP HTTP Transport Notice**: `seqclone mcp serve --transport streamable-http` is intended for local loopback use only and does not implement external network authentication; use the default `--transport stdio` for desktop AI Agent clients (WorkBuddy, Claude Code, Cursor).

## Supported Versions

| Version | Supported |
| :--- | :---: |
| `0.1.x` | Yes |

## Reporting a Vulnerability

Please **do not** open a public GitHub issue for security vulnerabilities.
Instead, use GitHub **Private Vulnerability Reporting** (Repository → Security → Advisories → *Report a vulnerability*) with reproduction steps and affected versions. We aim to acknowledge reports within 72 hours and ship a fix promptly.
