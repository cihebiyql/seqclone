## Summary
Describe what changed and why.

## Checklist
- [ ] `ruff check src tests packaging` passes with 0 errors
- [ ] `mypy src/seqclone packaging` passes with 0 errors
- [ ] `pytest tests -v` passes (including scientific, security, CLI, MCP, and license compliance gates)
- [ ] Frontend typechecks and builds cleanly (`cd web && npx tsc --noEmit && npm run build`) and `python packaging/collect_third_party_notices.py --check` passes
- [ ] No GPL / AGPL / non-commercial dependencies, private paths, proprietary sequences, or compiled build artifacts committed
- [ ] `README.md` / `CHANGELOG.md` / `llms.txt` updated if behavior changed
