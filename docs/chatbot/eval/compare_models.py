"""Compare two generation models on the same questions through the chatbot's own
pipeline. Run it by hand before changing GEN_MODEL in config.py; the monthly
model-review issue (check_models.py) points here. It spends real tokens.

    python docs/chatbot/eval/compare_models.py --b <candidate-id> --estimate   # no model calls
    python docs/chatbot/eval/compare_models.py --b <candidate-id>
    python docs/chatbot/eval/compare_models.py --b <candidate-id> --thinking-b disabled --effort-b low

Model A defaults to the current config.GEN_MODEL with the current settings. Needs
ANTHROPIC_API_KEY and VOYAGE_API_KEY. Retrieval (index fetch + query embeddings)
is done once and cached, so both models see byte-identical prompts. Results go to
<repo>/tmps/chatbot_compare/ (git-ignored): compare_models.csv with answers,
citations, stop reasons, tokens, latency and cost, plus a summary on stdout.
Use --reuse-a <csv> to skip re-running model A. Prices come from PRICES below;
a model without a price still runs, with cost shown as n/a. Look at: answers that stop
on max_tokens, refusals, citation format, and cost per question, not per token.
"""
import argparse
import csv
import json
import os
import statistics
import sys
import time
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent))
OUT_DIR = HERE.parents[2] / "tmps" / "chatbot_compare"

import config  # noqa: E402
import embeddings  # noqa: E402
import engine  # noqa: E402
import prompts  # noqa: E402
import retrieval  # noqa: E402

# Prices in $ per 1M tokens (input, output); cache reads are costed at 0.1x and 5-minute
# cache writes at 1.25x of input. Copied from MODEL_PRICING in the aoi-bot repo (stats.py);
# not re-checked against the live page, so verify at
# https://platform.claude.com/docs/en/about-claude/pricing before relying on them.
# Haiku 5.5 is the price for prompts up to 100K tokens ($0.50 / $2.50 beyond), far
# above what one chatbot prompt needs. A model not listed runs with cost shown as n/a.
PRICES = {
    "claude-haiku-4-5-20251001": (1.00, 5.00),
    "claude-haiku-5-5": (0.10, 0.50),
    "claude-sonnet-4-6": (3.00, 15.00),
    "claude-sonnet-5-5": (2.00, 10.00),
    "claude-opus-5-5": (4.00, 20.00),
    "claude-fable-5-2": (8.00, 40.00),
}

QUESTIONS = [
    # from docs/chatbot/eval/questions.yaml
    "create a WasteStream with flow and COD",
    "dynamic simulation pitfalls",
    "how do I load and run the BSM1 system?",
    "how do I set up SCADA/Modbus integration?",
    "how do I create a Component from an existing chemical?",
    # components / streams
    "What is the difference between a Component and a Chemical in QSDsan?",
    "How do I define a custom set of components and set it as the thermo?",
    "How do I create a WasteStream from composite variables like COD, TKN and TP?",
    "How do I get the COD or TSS of a WasteStream after mixing two streams?",
    "What are the units of flow rates in a WasteStream?",
    # SanUnit / System
    "How do I create a custom SanUnit with my own _run and _design methods?",
    "What is the difference between _run, _design and _cost in a SanUnit?",
    "How do I connect units into a System and simulate it?",
    "How do I handle a recycle stream and what are the convergence settings?",
    "How do I add a cost item to a unit using the cost decorator?",
    # TEA / LCA / uncertainty
    "How do I set up a TEA for my system?",
    "How do I calculate the net present value or equivalent annual cost?",
    "How do I do a life cycle assessment with LCA and ImpactItem?",
    "How do I create an ImpactIndicator and ImpactItem for electricity use?",
    "How do I run a Monte Carlo uncertainty analysis with Model and Parameter?",
    "How do I run a sensitivity analysis with Spearman or Morris?",
    # dynamic / processes
    "How do I run a dynamic simulation and record state time series?",
    "How do I create a Process with stoichiometry and rate equations?",
    "How do I use ADM1 for anaerobic digestion in QSDsan?",
    "What is the difference between ASM1 and ASM2d in QSDsan?",
    "Why does my dynamic simulation fail with a stiff ODE solver warning?",
    # errors / FAQ / contributing
    "I get ModuleNotFoundError when importing qsdsan, what should I do?",
    "How do I install Graphviz so that system.diagram() works?",
    "How do I set up a development environment to contribute to QSDsan?",
    "What is a good way to use AI tools when contributing to QSDsan?",
    # out of scope (refusal behavior)
    "What is the capital of France?",
]


def retrieve_all(questions, cache):
    if cache.exists():
        data = json.loads(cache.read_text(encoding="utf-8"))
        if [d["question"] for d in data] == questions:
            return data
    records = retrieval.load_index(config.INDEX_URL)
    out = []
    for q in questions:
        item = {"question": q, "route": "model"}
        if prompts.is_smalltalk(q):
            item["route"] = "smalltalk"
        elif prompts.is_exposan_question(q):
            item["route"] = "exposan_pointer"
        else:
            vec = embeddings.embed_texts([q], input_type="query")[0]
            hits = retrieval.cosine_top_k(vec, records, k=config.TOP_K)
            item["top_score"] = hits[0][1] if hits else None
            if not hits or hits[0][1] < config.SIMILARITY_THRESHOLD:
                item["route"] = "below_threshold"
            else:
                retrieved = [r for r, _ in hits]
                item["user_prompt"] = prompts.build_user_prompt(q, retrieved)
                item["sources"] = [{k: r[k] for k in ("url", "title", "source")} for r in retrieved]
        out.append(item)
    cache.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    return out


def generate(client, model, effort, user_prompt, thinking="default", max_tokens=1024):
    kwargs = dict(
        model=model,
        max_tokens=max_tokens,
        system=[{"type": "text", "text": prompts.SYSTEM_PROMPT, "cache_control": {"type": "ephemeral"}}],
        messages=[{"role": "user", "content": user_prompt}],
    )
    extra = {}
    if effort != "none":
        extra["output_config"] = {"effort": effort}
    if thinking == "disabled":
        extra["thinking"] = {"type": "disabled"}
    if extra:
        kwargs["extra_body"] = extra
    t0 = time.perf_counter()
    resp = client.messages.create(**kwargs)
    dt = time.perf_counter() - t0
    text = "".join(b.text for b in resp.content if getattr(b, "type", None) == "text")
    u = resp.usage
    return {
        "text": text,
        "seconds": dt,
        "stop_reason": resp.stop_reason,
        "in": u.input_tokens,
        "out": u.output_tokens,
        "cache_read": getattr(u, "cache_read_input_tokens", 0) or 0,
        "cache_write": getattr(u, "cache_creation_input_tokens", 0) or 0,
        "thinking_blocks": sum(getattr(b, "type", "") == "thinking" for b in resp.content),
    }


def finish(item, raw):
    """Same post-processing as engine.answer_question. Returns (answer, cited, explicit)."""
    answer = prompts.append_code_disclaimers(raw["text"])
    if not answer.strip():
        return prompts.refusal_message(), [], False
    n = len(item["sources"])
    explicit_list = engine._used_citation_numbers(answer, n)
    return answer, explicit_list or list(range(1, n + 1)), bool(explicit_list)


def cost(model, r):
    """USD for one call, or None when the model has no price in PRICES."""
    if model not in PRICES:
        return None
    pin, pout = PRICES[model]
    return (r["in"] * pin + r["cache_read"] * pin * 0.1 + r["cache_write"] * pin * 1.25 + r["out"] * pout) / 1e6


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", default=config.GEN_MODEL, help="default: the current config.GEN_MODEL")
    ap.add_argument("--b", required=True, help="candidate model id")
    ap.add_argument("--effort-a", default=config.GEN_EFFORT or "none", help="none|low|medium|high (default: current config)")
    ap.add_argument("--effort-b", default="none")
    ap.add_argument("--thinking-a", default="disabled" if config.GEN_EFFORT else "default", help="default|disabled")
    ap.add_argument("--thinking-b", default="default", help="default|disabled")
    ap.add_argument("--max-tokens-a", type=int, default=config.GEN_MAX_TOKENS)
    ap.add_argument("--max-tokens-b", type=int, default=config.GEN_MAX_TOKENS)
    ap.add_argument("--reuse-a", default=None, help="CSV from an earlier run; copy its a_* columns instead of calling model A")
    ap.add_argument("--limit", type=int, default=len(QUESTIONS))
    ap.add_argument("--estimate", action="store_true", help="retrieval only; print a cost estimate, call no model")
    ap.add_argument("--out", default=str(OUT_DIR / "compare_models.csv"))
    args = ap.parse_args()

    for m in (args.a, args.b):
        if m not in PRICES:
            print(f"Note: no price recorded for {m}; cost shown as n/a (token totals are still "
                  f"reported). Add it to PRICES in this file to get costs.")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    questions = QUESTIONS[: args.limit]
    cache = OUT_DIR / "retrieval_cache.json"
    if not cache.exists() and not os.environ.get("VOYAGE_API_KEY"):
        sys.exit("Missing environment variable: VOYAGE_API_KEY")
    if not args.estimate and not os.environ.get("ANTHROPIC_API_KEY"):
        sys.exit("Missing environment variable: ANTHROPIC_API_KEY")

    items = retrieve_all(questions, cache)
    routed = [i for i in items if i["route"] == "model"]
    skipped = {i["question"][:45]: i["route"] for i in items if i["route"] != "model"}
    print(f"{len(routed)}/{len(items)} questions reach the model; not sent to a model: {skipped}")

    sys_tok = len(prompts.SYSTEM_PROMPT) / 4
    est_in = sum(len(i["user_prompt"]) / 4 + sys_tok for i in routed)
    for m, max_tok in ((args.a, args.max_tokens_a), (args.b, args.max_tokens_b)):
        if m not in PRICES:
            print(f"estimate {m}: ~{est_in:,.0f} input tokens for {len(routed)} calls; cost n/a (no price recorded)")
            continue
        pin, pout = PRICES[m]
        lo = (est_in * pin + len(routed) * 400 * pout) / 1e6
        hi = (est_in * pin + len(routed) * max_tok * pout) / 1e6
        print(f"estimate {m}: ~{est_in:,.0f} input tokens, ${lo:.3f} to ${hi:.3f} for {len(routed)} calls")
    if args.estimate:
        return

    import anthropic

    client = anthropic.Anthropic()
    rows = []
    old = {}
    if args.reuse_a:
        with open(args.reuse_a, encoding="utf-8", newline="") as f:
            old = {r["question"]: r for r in csv.DictReader(f)}
    for n, item in enumerate(routed, 1):
        row = {"question": item["question"], "top_score": round(item["top_score"], 3)}
        for tag, model, effort, think, mt in (
            ("a", args.a, args.effort_a, args.thinking_a, args.max_tokens_a),
            ("b", args.b, args.effort_b, args.thinking_b, args.max_tokens_b),
        ):
            if tag == "a" and old:
                row.update({k: v for k, v in old[item["question"]].items() if k.startswith("a_")})
                continue
            r = generate(client, model, effort, item["user_prompt"], think, mt)
            answer, used, explicit = finish(item, r)
            c = cost(model, r)
            row.update({
                f"{tag}_answer": answer,
                f"{tag}_cited": " ".join(map(str, used)),
                f"{tag}_explicit_cites": explicit,
                f"{tag}_refused": answer == prompts.refusal_message() or "does not appear to cover" in answer,
                f"{tag}_stop": r["stop_reason"],
                f"{tag}_in": r["in"] + r["cache_read"] + r["cache_write"],
                f"{tag}_out": r["out"],
                f"{tag}_think_blocks": r["thinking_blocks"],
                f"{tag}_sec": round(r["seconds"], 2),
                f"{tag}_usd": "" if c is None else round(c, 6),
            })
        rows.append(row)
        print(f"  {n}/{len(routed)}", end="\r")

    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    print()
    n = len(rows)
    for tag, m, e in (("a", args.a, args.effort_a), ("b", args.b, args.effort_b)):
        lat = sorted(float(r[tag + "_sec"]) for r in rows)
        tin = sum(int(float(r[tag + "_in"])) for r in rows)
        tout = sum(int(float(r[tag + "_out"])) for r in rows)
        if all(str(r[tag + "_usd"]) != "" for r in rows):
            usd = sum(float(r[tag + "_usd"]) for r in rows)
            cost_txt = f"total=${usd:.4f} per-question=${usd/n:.5f}"
        else:
            cost_txt = "cost=n/a (no price recorded)"
        print(f"{m} (effort={e}): in={tin:,} out={tout:,} {cost_txt} "
              f"latency median={statistics.median(lat):.1f}s p90={lat[int(0.9*(n-1))]:.1f}s  "
              f"out median={statistics.median(int(float(r[tag + '_out'])) for r in rows)}")
        print(f"   empty/refused={sum(str(r[tag+'_refused']) == 'True' for r in rows)}  "
              f"stop_reason!=end_turn={sum(r[tag+'_stop'] != 'end_turn' for r in rows)}  "
              f"no explicit [n] cites={sum(str(r[tag+'_explicit_cites']) != 'True' for r in rows)}  "
              f"thinking blocks={sum(int(r[tag+'_think_blocks']) for r in rows)}")
    diff = [r for r in rows if r["a_cited"] != r["b_cited"] or str(r["a_refused"]) != str(r["b_refused"])]
    print(f"\nCitation set or refusal differs on {len(diff)}/{n}:")
    for r in diff:
        print(f"* {r['question']}\n    A cited [{r['a_cited']}] refused={r['a_refused']} | "
              f"B cited [{r['b_cited']}] refused={r['b_refused']}")
    print(f"\nFull answers: {args.out}")


if __name__ == "__main__":
    main()
