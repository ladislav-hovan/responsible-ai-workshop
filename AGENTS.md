# Agent guidance

- The source of truth for intended behaviour is `/workspaces/responsible-ai-workshop/spec/spec.md`.
- Code, comments, tests, and generated outputs are implementation artifacts, not the source of truth.
- If the spec, code, and tests disagree, follow the spec and update code/tests to match.
- If requirements are unclear, incomplete, or inconsistent, raise that explicitly instead of inventing behaviour.
- Prefer minimal, targeted changes that satisfy the spec.
- Do not commit input datasets, generated plots, temporary files, caches, or other derived data to Git.
- Keep new tests small, fictional, and fast when possible; do not rely on full workshop datasets unless the task explicitly requires it.