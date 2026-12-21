# Policy-Rule Counterfactuals after the Lucas Critique, Paper 6: The largest reform step that can be evaluated in advance

Tohid Atashbar. Version v1.0, 4 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.24848460 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.24848461 .

This is Paper 6 of the series "Policy-Rule Counterfactuals after the Lucas Critique".

## What this is

A paper (`paper/paper_gradual_reform.pdf`, 21 pages, with its LaTeX source) and two programs that check every formula of its statements and produce every number of its examples (`scripts/`).

## The question

When the economy reacts to the policy rule in force, how large a reform can be evaluated before it is tried? The
setting is a finite Markov decision process whose rewards and transitions depend on the rule deployed and change
by at most `L_r` and `L_P` per unit of distance between rules.

## What is proved

- The limit of what past rules reveal (Theorem 3). There are two economies within the bounds that behave
  identically under every rule already tried and differently under the new rule. When the environments under the
  rules already tried are known exactly, the smallest worst-case error of any evaluation of a new rule at distance
  `d` from the nearest of them is exactly `rho_J(d)`, a closed form (two or more states); with any finite amount of data the error is at
  least this. Evaluating the new rule in the nearest environment already observed has worst-case error at most
  twice this, and the factor 2 is reached.
- How far one step can go (Proposition 5). The value of a new rule can be certified in advance, within a
  tolerance `eps`, exactly when the step is no longer than `s*(eps)`, a closed form; for small `eps` it is about
  `eps (1 - delta)^2 / ((1 - delta) L_r + delta L_P / 2)`. A reform of length `D` needs at least `ceil(D / s*)`
  deployments, and on a line exactly that many (the target included; `s*` finite). Plans that adapt to the data
  need as many in the worst case. Data from the rules already tried do not lengthen the step, and the step
  shrinks with the horizon.
- Example: discount factor 0.95, `L_r = 0`, `L_P = 1/2`, tolerance 2.5 percent of the value range, reform of
  length 1: `s* = 2/361`, 181 deployments.

## What is known and is used as such

- That projections are reliable only near observed policy, and rest on a priori restrictions beyond it: Sims
  (1982, pp. 118-122). Gradualism from parameter uncertainty: Brainard (1967), Sack (1998).
- The tight simulation bound and the two-environment example: Lobel and Parr (2024).
- The one-state interval (Theorem 1) and the finite-sample theory (Theorems 2 and 4): known results or instances
  of known theory; the paper gives the sources.
- The two statements listed under "What is proved" are short corollaries of these results. No new technique is
  claimed. We did not find an earlier statement of them. Section 8 of the paper gives the credits statement by
  statement.

## Limits

- The bounds `L_r` and `L_P` are not observed; deployed environments give lower bounds for them, never upper
  bounds.
- The result certifies values before deployment. It is not an optimal reform path.
- It is a worst case over the class.
- The environment is assumed to depend only on the rule in force (Sims 1982, p. 122, on time patterns of policy).
- The exact statements assume exact knowledge of the environments already deployed; finite samples only add error.
- Choosing a policy (regret) is not treated. The Markov decision process is a stylised stand-in for an economy;
  no model is estimated and there is no real data.

## How to check

See `scripts/README.md` for the commands, expected outputs and running times; saved outputs are in
`scripts/outputs/`. To rebuild the paper: `pdflatex paper_gradual_reform.tex`, twice, in `paper/`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of the AI system Claude (Anthropic) and his own tool,
Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's
direction and step-by-step guidance; see the section of that name in the paper. The author is responsible for the
content and for any errors.

## Licence

Paper and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Policy-Rule Counterfactuals after the Lucas Critique, Paper 6: The largest reform step that can be evaluated in advance.* Version 1.0, 4 December 2026. https://doi.org/10.5281/zenodo.24848460 (all versions); https://github.com/tatashbar/lucas-critique-paper-6-largest-reform-step.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
