"""Orchestrate one question: embed -> retrieve -> threshold/refuse -> Claude -> cite.

Pure and dependency-injected: embed_fn and claude_client are passed in so the
whole contract is testable without network.
"""
import re

import config
import prompts
import retrieval


def _used_citation_numbers(answer: str, n: int) -> list[int]:
    """Return excerpt numbers actually referenced as [i] in the answer, in order."""
    seen = []
    for m in re.finditer(r"\[(\d+)\]", answer):
        i = int(m.group(1))
        if 1 <= i <= n and i not in seen:
            seen.append(i)
    return seen


def answer_question(
    question,
    records,
    embed_fn,
    claude_client,
    *,
    top_k,
    threshold,
    gen_model,
):
    """Return {"answer": str, "citations": list[dict]}."""
    # Non-technical: greetings and capability/meta questions get a friendly welcome.
    if prompts.is_smalltalk(question):
        return {"answer": prompts.greeting_message(), "citations": []}

    # EXPOsan / "what systems" questions are pointed to the Systems page and the
    # EXPOsan repo rather than answered from the index (EXPOsan is not indexed).
    if prompts.is_exposan_question(question):
        return {"answer": prompts.exposan_pointer_message(), "citations": []}

    query_vec = embed_fn([question], input_type="query")[0]
    hits = retrieval.cosine_top_k(query_vec, records, k=top_k)

    if not hits or hits[0][1] < threshold:
        return {"answer": prompts.refusal_message(), "citations": []}

    retrieved = [record for record, _score in hits]
    user_prompt = prompts.build_user_prompt(question, retrieved)

    kwargs = {}
    if config.GEN_EFFORT:
        # Sent via extra_body so it works on older anthropic SDKs too.
        kwargs["extra_body"] = {
            "output_config": {"effort": config.GEN_EFFORT},
            "thinking": {"type": "disabled"},
        }
    resp = claude_client.messages.create(
        model=gen_model,
        max_tokens=config.GEN_MAX_TOKENS,
        system=[
            {
                "type": "text",
                "text": prompts.SYSTEM_PROMPT,
                "cache_control": {"type": "ephemeral"},
            }
        ],
        messages=[{"role": "user", "content": user_prompt}],
        **kwargs,
    )
    answer = "".join(
        block.text for block in resp.content if getattr(block, "type", None) == "text"
    )
    answer = prompts.append_code_disclaimers(answer)

    if not answer.strip():
        return {"answer": prompts.refusal_message(), "citations": []}

    used = _used_citation_numbers(answer, len(retrieved))
    if not used:  # answer cited nothing explicitly: surface all retrieved sources
        used = list(range(1, len(retrieved) + 1))
    citations = [
        {
            "n": i,
            "url": retrieved[i - 1]["url"],
            "title": retrieved[i - 1]["title"],
            "source": retrieved[i - 1]["source"],
        }
        for i in used
    ]
    return {"answer": answer, "citations": citations}
