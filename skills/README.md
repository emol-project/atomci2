# Agent skills for ATOMCI2

Folders in the Agent Skills format (`SKILL.md` + references), for coding
agents (Claude Code, Codex, ...) that run ATOMCI2 for a user.

| Skill | What for |
|---|---|
| `atomci2-term-id/` | Identify measured levels of 3d-element ions (configuration, LS term, J) with ATOMCI2. |

Use: build and install ATOMCI2 (`INSTALL.md`; the skill's `references/install.md` has the short version),
then make the skill visible to the agent, e.g. for Claude Code

```sh
mkdir -p ~/.claude/skills && ln -s "$PWD/skills/atomci2-term-id" ~/.claude/skills/
```

(or `.claude/skills/` of a work directory). Other agents read `AGENTS.md` at the top of the repository,
which points to the skill.

The tools the skill runs (`cahf`, `atomci_id`) are in `scripts/cahf/` and are installed by `make install`.
