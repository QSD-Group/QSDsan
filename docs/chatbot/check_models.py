"""Monthly check for new Claude models. Run by .github/workflows/model-review.yml;
also usable by hand:

    python docs/chatbot/check_models.py --out model_review.md
    python docs/chatbot/check_models.py --update      # mark the current list as seen

Needs no API key or network access: it reads the model IDs that the installed
`anthropic` SDK knows about (the `Model` literal) and compares them with
`known_models.txt`. A new ID that is not in that file means a model was
released since the last review. The SDK list carries no release dates or
prices, so the report links to the live pages; whether a model is cheaper or
better is for you to test (see the checklist in the report).

Writes the report only when there is something new, so the workflow opens an
issue only then. The first line is "# <title>" and the rest is the issue body.
"""

import argparse
import sys
import typing
from pathlib import Path

import config

KNOWN = Path(__file__).with_name("known_models.txt")
PRICING_URL = "https://platform.claude.com/docs/en/about-claude/pricing"
MODELS_URL = "https://platform.claude.com/docs/en/about-claude/models/overview"


def sdk_models() -> list[str]:
    """Model IDs the installed anthropic SDK knows about."""
    from anthropic.types.model import Model

    ids = []
    for arg in typing.get_args(Model):
        ids.extend(typing.get_args(arg))  # the Literal[...] member; `str` has no args
    return ids


def read_known(path: Path = KNOWN) -> set[str]:
    return {
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    }


def build_report(models: list[str], known: set[str], current: str, sdk_version: str) -> str | None:
    """Return the markdown report, or None when nothing is new. Pure function."""
    new = [m for m in models if m not in known]
    current_listed = current in models
    if not new and current_listed:
        return None

    lines = []
    if new:
        lines += [f"# Model review: {len(new)} new Claude model ID(s) in the SDK", ""]
    else:
        lines += [f"# Model review: `{current}` is no longer in the SDK model list", ""]

    lines += [f"Chatbot model: `{current}` (`CHATBOT_GEN_MODEL` in `docs/chatbot/config.py`). "
              f"anthropic SDK {sdk_version}.", ""]
    if not current_listed:
        lines += [f"**`{current}` is not in this SDK's model list.** It may be retired or "
                  "renamed, or the SDK may be out of date. Check the models page below.", ""]
    if new:
        # Same family as the current model first: those are the likeliest replacements.
        family = next((f for f in ("haiku", "sonnet", "opus") if f in current), "")
        new.sort(key=lambda m: (family not in m, m))
        lines += ["## New model IDs", "", "| ID | Same family as current |", "|---|---|"]
        lines += [f"| `{m}` | {'yes' if family and family in m else ''} |" for m in new]
        lines += [""]

    lines += [
        "## Checklist",
        "",
        f"- [ ] Prices and deprecations: {PRICING_URL} and {MODELS_URL}",
        "- [ ] Compare the candidate with the current model (add its price to `PRICES` in "
        "`docs/chatbot/eval/compare_models.py` first if you want a cost; without one it shows n/a): "
        "`python docs/chatbot/eval/compare_models.py --b <id> --estimate`, then without "
        "`--estimate` (needs `ANTHROPIC_API_KEY` and `VOYAGE_API_KEY`; spends tokens). Per-token "
        "price is not per-run cost: newer models can use more tokens for the same text. A model "
        "that thinks by default may need `--thinking-b disabled --effort-b low` (and the same "
        "in `config.py`); one without those settings needs `CHATBOT_GEN_EFFORT=\"\"`.",
        "- [ ] To switch: change the default in `docs/chatbot/config.py`, the model strings in "
        "`docs/chatbot/tests/`, and the model mentions in `docs/chatbot/README.md` and `DESIGN.md`",
        "- [ ] Mark these as seen: `python docs/chatbot/check_models.py --update` and commit "
        "`known_models.txt` (until then the next monthly run comments here again)",
        "",
        "_Opened automatically by the model-review workflow._",
    ]
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="model_review.md")
    ap.add_argument("--update", action="store_true", help="rewrite known_models.txt from the SDK list")
    args = ap.parse_args()

    import anthropic

    models = sdk_models()
    if args.update:
        KNOWN.write_text(
            "# Claude model IDs already reviewed for the docs chatbot (see check_models.py).\n"
            + "\n".join(models) + "\n",
            encoding="utf-8",
        )
        print(f"Wrote {len(models)} IDs to {KNOWN}")
        return

    report = build_report(models, read_known(), config.GEN_MODEL, anthropic.__version__)
    if report is None:
        print("No new models.")
        sys.exit(0)
    Path(args.out).write_text(report, encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
