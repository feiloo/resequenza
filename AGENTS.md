# Repository Guidelines

## Project Structure & Module Organization
This repository is currently minimal and does not yet define application modules. Use this layout as you add code:
- `src/`: application/source code
- `tests/`: automated tests mirroring `src/`
- `assets/`: static files (images, sample data, fixtures)
- `scripts/`: local automation helpers
- `docs/`: design notes and contributor-facing documentation

Keep modules small and focused. Group by feature first, then by technical layer where needed.

## Build, Test, and Development Commands
No project-specific build/test pipeline is configured yet. Until one is added, use:
- `ls -la`: quick workspace check
- `rg --files`: list repository files
- `git init` (if needed): initialize version control

When build/test tooling is introduced, add canonical commands to this section (for example, `make test`, `npm test`, or `pytest`).

## Coding Style & Naming Conventions
Use clear, consistent naming:
- Directories/files: `kebab-case` for docs and assets, language-standard naming for code
- Test files: mirror source paths; use names like `test_<feature>.*` where applicable
- Keep functions/classes focused; avoid large multi-purpose modules

Follow formatter/linter defaults for the chosen language and commit formatting config with the first production code.

## Testing Guidelines
There is no test framework configured yet. Contributors should:
- Add tests with each feature or bug fix
- Prefer deterministic unit tests over manual-only validation
- Store test fixtures under `tests/fixtures/` when needed

If automated tests are not possible for a change, document manual verification steps in the PR.

## Commit & Pull Request Guidelines
Because this repository has no commit history yet, use Conventional Commits from the start:
- `feat: add initial parser`
- `fix: handle empty input`
- `docs: add setup notes`

PRs should include:
- A short summary of what changed and why
- Linked issue/task (if available)
- Test evidence (command output or clear manual test steps)
