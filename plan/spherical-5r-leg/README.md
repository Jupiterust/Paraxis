# Spherical 5R robotic leg project skill

This English-language package lets an AI assistant pick up one learner's robotic leg project. It is plain Markdown and carries no software dependencies. The project and progress snapshot is dated **2026-11-07**. Tutoring defaults to Chinese.

## Use with an assistant that supports skills

1. Unzip the package. Find the folder named `spherical-5r-leg` that directly contains `SKILL.md`.
2. Copy that whole folder to the host's skills directory, keeping its files and `examples` subfolder together. For example, in a Codex repository the resulting path is `.agents/skills/spherical-5r-leg/SKILL.md`. Codex also accepts `~/.agents/skills/spherical-5r-leg/SKILL.md` for user-wide discovery. [Codex skill installation and discovery](https://developers.openai.com/codex/skills/)
3. In the host's skill picker, select `spherical-5r-leg` or invoke it by name. In Codex, an example request is `Use $spherical-5r-leg to summarize where I stopped. Let me choose the next lesson.`

## Use with any text-based assistant

Paste the entire text of [PROJECT_CONTEXT.md](PROJECT_CONTEXT.md) into a new chat. If the assistant accepts files, upload that file instead. It contains enough context to stand alone. For the precise checkpoint and roadmap, also paste or upload [LEARNING_PROGRESS.md](LEARNING_PROGRESS.md). A chat receiving pasted text only has access to the material you actually include.

After supplying the context, you can open with this request.

> Use this as my project background. Reply in Chinese. Tell me which parts of the ideal spherical 5R I have studied, what is still unknown about my Fusion model, and which topic comes next. Let me choose whether to start it.

When you choose to start the next lesson, use a request like this.

> Start workspace analysis for one ideal spherical 5R. Define what a reachable direction means before introducing a grid of motor angles. Label any example geometry and show one test by hand.

## Files

| File | When to use it |
| --- | --- |
| [SKILL.md](SKILL.md) | Entry point and tutor instructions for a skill-aware assistant. |
| [PROJECT_CONTEXT.md](PROJECT_CONTEXT.md) | Authoritative project background and standalone text to share. |
| [LEARNING_PROGRESS.md](LEARNING_PROGRESS.md) | Dated learner-reported coverage, open milestones and timing. |
| [IDEAL_5R_EXAMPLE.md](examples/IDEAL_5R_EXAMPLE.md) | Optional worked FK, IK and Jacobian example with expected numerical values. |
| [REFERENCES.md](REFERENCES.md) | The two learner-supplied video links and the limits of their attribution. |

To refresh the handoff, date new progress in the learning record. Update the project context when a design decision, measurement or schedule change is confirmed. Keep the two dates and their summaries consistent when sharing a revised package.
