# Counterexamples to the Strong 2-Kernel Half-Bound for Split Digraphs

A short note resolving in the negative an open question/remark from Section 2 of **Tung Nguyen, Alex Scott, and Paul Seymour**, *"Distant digraph domination"* ([arXiv:2409.05039](https://arxiv.org/abs/2409.05039), *The Electronic Journal of Combinatorics* **33**(1), 2026, #P1.32).

> **Summary.**
> In Section 2 of *Distant digraph domination* (EJC 33(1), 2026, #P1.32; arXiv:2409.05039), Nguyen, Scott, and Seymour proved that every split digraph $G$ with no sources admits a $2$-kernel of size at most $|G|/2$, and remarked that they did not know whether the same $|G|/2$ bound holds when the $2$-kernel is required to be *strong*. This note resolves that question in the negative: the $43$-vertex split digraph $G_{1,7}$ (with no sources and a unique split) has an ordinary $2$-kernel of size $2$, whereas every strong $2$-kernel has size at least $22 > 21.5 = |G_{1,7}|/2$. Within the constructed family $G_{k,m}$, $G_{1,7}$ is the smallest counterexample ($G_{1,6}$ has $38$ vertices and minimum strong $2$-kernel size $19 = 38/2$); it is not claimed to be the minimum-order counterexample over all split digraphs. More generally, the explicit family $G_{k,m}$ shows that the minimum strong $2$-kernel size can approach $\frac{2}{3}|G|$.

![Structure of counterexample G(k, m)](diagram.svg)

---

## The Open Question

Let $G$ be a finite **oriented graph** (a digraph with no loops, parallel arcs, or directed $2$-cycles).
- A **split** of $G$ is a partition $(S, T)$ of $V(G)$ such that $S$ is a stable set and $G[T]$ is a tournament. An oriented graph admitting a split is a **split digraph**.
- A **$2$-kernel** (or *quasi-kernel*) $K \subseteq V(G)$ is a stable set such that every $u \in V(G)$ is reachable from $K$ by a directed path of length at most $2$ ($K$ *$2$-covers* $V(G)$).
- A $2$-kernel $K$ is **strong** (with respect to $(S, T)$) if for every $t \in T$, either some vertex in $K$ $1$-covers $t$ (i.e., $t \in K$ or $x \to t$ for some $x \in K$), or some vertex in $K \cap T$ $2$-covers $t$.

In Theorem 1.2 / 2.1 of [arXiv:2409.05039](https://arxiv.org/abs/2409.05039), Nguyen, Scott, and Seymour proved that every split digraph $G$ with no sources admits a $2$-kernel of size at most $|G|/2$. In Section 2, immediately after Theorem 2.1, they remark:

> *"A 2-kernel $K$ is **strong** if for every vertex $v \in T$, either there is a vertex in $K$ that $1$-covers $v$, or a vertex in $K \cap T$ that $2$-covers $v$. (We do not know whether 1.2 remains true if we ask for a strong 2-kernel of size at most $|G|/2$.)"*

## Main Result

**Theorem.** For every pair of positive integers $k, m \ge 1$, there exists a finite split digraph $G_{k,m}$ with **no sources**, a **unique** split $(S, T)$, and
$$|V(G_{k,m})| = (3k+2)m + 2k + 6$$
vertices such that:
1. $G_{k,m}$ admits an ordinary $2$-kernel of size $2$, whereas
2. every strong $2$-kernel $K$ of $G_{k,m}$ satisfies
   $$|K| \ge (2k+1)m + 1.$$

In particular:
- **$G_{1,7}$** has **$43$ vertices** ($|T| = 6$, $|S| = 37$, unique split), no sources, an ordinary $2$-kernel of size $2$, and minimum strong $2$-kernel size **$22 > 21.5 = |G_{1,7}|/2$**. This is the smallest counterexample **in the constructed family $G_{k,m}$** (for comparison, $G_{1,6}$ has $38$ vertices and minimum strong $2$-kernel size $19 = 38/2$); we do not claim that $43$ is the minimum order over all split digraphs.
- Letting $m \to \infty$ gives $\frac{|K|}{|G_{k,m}|} \ge \frac{2k+1}{3k+2} - o(1)$, and letting $k \to \infty$ yields:
  $$\sup_{G} \frac{\min\{\,|K| : K \text{ is a strong } 2\text{-kernel of } G\,\}}{|G|} \ge \frac{2}{3}.$$

## Construction of $G_{k,m}$

Let $r = 2k + 1$. Define $G_{k,m}$ with partition $(S, T)$ as follows:

- **Tournament $T$ ($2k+4$ vertices):**
  $$T = \{p_0, p_1, b\} \cup \{t_0, t_1, \dots, t_{r-1}\}.$$
  Orient $T$ as a tournament by:
  - $t_i \to t_{(i+j) \bmod r}$ for all $i \in \mathbb{Z}_r$ and $j \in \{1, \dots, k\}$ (a regular tournament on $r = 2k+1$ vertices),
  - $t_i \to p_0$ and $t_i \to p_1$ for all $i \in \mathbb{Z}_r$,
  - $p_0 \to p_1$,
  - $p_0 \to b$ and $p_1 \to b$,
  - $b \to t_i$ for all $i \in \mathbb{Z}_r$.

- **Stable set $S$ ($2 + (3k+2)m$ vertices):**
  $$S = \{v, d\} \cup Q \cup \bigcup_{i=0}^{r-1} S_i,$$
  where $|Q| = (k+1)m$ and $|S_i| = m$ for each $i \in \mathbb{Z}_r$. Orient the arcs between $S$ and $T$ by:
  - $p_0 \to v$, $v \to b$, and $v \to t_i$ for all $i \in \mathbb{Z}_r$ (note: $v$ is non-adjacent to $p_1$),
  - $p_1 \to d$,
  - $b \to q$ for all $q \in Q$,
  - $t_i \to s$ for all $i \in \mathbb{Z}_r$ and all $s \in S_i$.

## Complete Proof

1. **Oriented graph and no sources.** Every pair in $T$ has exactly one arc, $S$ is stable, and no pair between $S$ and $T$ has arcs in both directions. Every vertex has in-degree at least $1$: $t_i \to p_0$, $p_0 \to p_1$, $p_0 \to b$, $b \to t_i$, $p_0 \to v$, $p_1 \to d$, $b \to q$ ($\forall q \in Q$), and $t_i \to s$ ($\forall s \in S_i$).

2. **Unique split $(S, T)$.** Let $(S', T')$ be any split of $G_{k,m}$. Since $T$ is a clique and $S'$ is stable, $|T \cap S'| \le 1$; since $S$ is stable and $T'$ is a clique, $|S \cap T'| \le 1$.
   - No $s \in S$ is adjacent to all of $T$: $v$ is non-adjacent to $p_1$, and every $s \in S \setminus \{v\}$ has degree $1$ whereas $|T| = 2k+4 \ge 6$.
   - No $t \in T$ is non-adjacent to all of $S$: $p_0 \to v$, $p_1 \to d$, $b \to Q$, and $t_i \to S_i$.
   - No single swap $(t, s) \in T \times S$ works: $s$ adjacent to $T \setminus \{t\}$ forces $(t, s) = (p_1, v)$, but $p_1$ is adjacent to $d \in S \setminus \{v\}$.
   Hence $(S, T)$ is the unique split of $G_{k,m}$.

3. **Ordinary $2$-kernel of size $2$.** The set $K_{\text{std}} = \{v, d\} \subseteq S$ is stable and $2$-covers $V(G_{k,m})$: $v$ $1$-covers $\{b\} \cup \{t_0, \dots, t_{r-1}\}$ and $2$-covers $Q$ (via $v \to b \to q$), every $S_i$ (via $v \to t_i \to s$), and $\{p_0, p_1\}$ (via $v \to t_0 \to p_0, p_1$); and $d$ covers itself. (It is not strong because $p_0, p_1 \in T$ are neither $1$-covered by $K_{\text{std}}$ nor $2$-covered by $K_{\text{std}} \cap T = \emptyset$.)

4. **Lower bound on every strong $2$-kernel.** Let $K$ be any strong $2$-kernel of $G_{k,m}$. Since $K$ is stable and $T$ is a tournament, $|K \cap T| \le 1$.
   - **Case 1: $K \cap T = \emptyset$.** Since $K$ is strong, $p_0 \in T$ must be $1$-covered by $K \subseteq S$, impossible because $N^-(p_0) \cap S = \emptyset$.
   - **Case 2: $K \cap T = \{p_1\}$.** Since $N^-(p_0) \cap S = \emptyset$, $p_0$ cannot be $1$-covered by $K \cap S$; and $N^+(p_1) = \{b, d\}$ has no arc to $p_0$ (as $p_0 \to b$ and $d$ has out-degree $0$), so $p_1$ does not $2$-cover $p_0$. Thus $p_0$ is not strongly covered.
   - **Case 3: $K \cap T = \{b\}$.** Since $v \to b$, stability forces $v \notin K$. Now $N^-(v) = \{p_0\}$, while $N^+(b) = \{t_0, \dots, t_{r-1}\} \cup Q$ does not contain $p_0$ (so $b$ does not $2$-cover $v$), and $N^-(p_0) \cap S = \emptyset$ (so no vertex of $K \cap S$ $2$-covers $v$). Hence $v$ is not $2$-covered by $K$, a contradiction.
   - **Case 4: $K \cap T = \{p_0\}$.** Since $p_0 \to v$, stability forces $v \notin K$. For every $i \in \mathbb{Z}_r$ and every $s \in S_i$, we have $N^-(s) = \{t_i\}$. Neither $p_0$ (whose out-neighbors are $\{p_1, b, v\}$, none having an arc to $s$) nor any vertex in $(K \cap S) \setminus \{s\}$ (since $v$ is the unique vertex of $S$ with an arc to $t_i$, and $v \notin K$) can $2$-cover $s$. Therefore $\bigcup_{i=0}^{r-1} S_i \subseteq K$, so
     $$|K| \ge 1 + \sum_{i=0}^{r-1} |S_i| = (2k+1)m + 1.$$
   - **Case 5: $K \cap T = \{t_i\}$ for some $i \in \mathbb{Z}_r$.** Since $v \to t_i$, stability forces $v \notin K$.
     - For every $q \in Q$, $N^-(q) = \{b\}$. Since $b \to t_i$, $t_i$ does not $2$-cover $q$; and since $v$ is the unique vertex of $S$ with an arc to $b$ and $v \notin K$, no vertex in $(K \cap S) \setminus \{q\}$ $2$-covers $q$. Thus $Q \subseteq K$.
     - For each of the $k$ indices $j \in \mathbb{Z}_r$ with $t_j \to t_i$ and every $s \in S_j$, $N^-(s) = \{t_j\}$. Since $t_j \to t_i$, $t_i$ does not $2$-cover $s$; and since $v$ is the unique vertex of $S$ with an arc to $t_j$ and $v \notin K$, no vertex in $(K \cap S) \setminus \{s\}$ $2$-covers $s$. Thus $S_j \subseteq K$.
     Hence
     $$|K| \ge 1 + |Q| + km = 1 + (k+1)m + km = (2k+1)m + 1.$$

   In every feasible case, $|K| \ge (2k+1)m + 1$. (Equality is achieved by $\{p_0\} \cup \bigcup_{i=0}^{r-1} S_i$ and by $\{t_i\} \cup Q \cup \bigcup_{t_j \to t_i} S_j$.) $\blacksquare$

## Verification & Peer Review

Run the zero-dependency exact verifier and test suite locally:

```bash
python3 verify.py
python3 -m unittest test_verify.py -v
```

| Instance | $\|V\|$ | $\|T\|$ | $\|S\|$ | $\|V\|/2$ | Min ordinary $2$-kernel | Exact min strong $2$-kernel | Ratio $\|K\|/\|V\|$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $G_{1,6}$ (boundary) | 38 | 6 | 32 | 19.0 | 2 | 19 | 0.5000 |
| $G_{1,7}$ (smallest in family) | 43 | 6 | 37 | 21.5 | 2 | **22** | 0.5116 |
| $G_{1,8}$ | 48 | 6 | 42 | 24.0 | 2 | **25** | 0.5208 |
| $G_{2,5}$ | 50 | 8 | 42 | 25.0 | 2 | **26** | 0.5200 |
| $G_{5,10}$ | 186 | 14 | 172 | 93.0 | 2 | **111** | 0.5968 |
| $G_{10,10}$ | 346 | 24 | 322 | 173.0 | 2 | **211** | 0.6098 |
| $G_{20,10}$ | 666 | 44 | 622 | 333.0 | 2 | **411** | 0.6171 |

**Verification & Feedback.** If you identify any error, edge case, or related prior reference, please open an [issue](https://github.com/Matthew-Eucaristo/strong-2kernel-split-digraphs/issues) or pull request.

## Files

- `README.md` — Problem statement, construction, complete proof, diagram, and verification summary.
- `diagram.svg` — Schematic of the $G_{k,m}$ construction and the five-case proof.
- `index.html` — Interactive web presentation with a $(k, m)$ parameter explorer.
- `proof.tex` — Self-contained LaTeX manuscript containing the full proof.
- `verify.py` — Standalone, zero-dependency Python verifier combining structural case analysis, a general-purpose definition-only exact branch-and-bound solver (cross-checking $G_{1,6}$, $G_{1,7}$, and $G_{2,5}$), and an optional SciPy MILP cross-check (whose run/skip status is printed explicitly).
- `test_verify.py` — Automated unit tests verifying all graph properties, brute-force equivalence of the general-purpose exact solver on random small split digraphs, and exact strong $2$-kernel bounds.
