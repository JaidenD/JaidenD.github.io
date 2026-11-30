---
title: Some Results on STLC
date: 2026-11-30
summary: Two draft papers from a week of working with Claude. Small-time local controllability is not finitely determined, and it is undecidable.
---

Inspired by Levent Alpöge's heavy use of LLMs in [his proof of the Riemann hypothesis](https://www.nature.com/articles/d41586-026-03812-7), on the weekend of November 21 I decided to try my hand at some problems in control theory that had interested me for a while.

These questions came to my attention in a reading group on Bullo and Lewis's book *Geometric Control of Mechanical Systems*. They're about the nature of small-time local controllability, or STLC. I've been thinking about geometric conditions for STLC, and about a few associated problems: whether STLC is finitely determined, and whether, on the broadest class of systems, there actually exists an if and only if condition for it. In other words, whether it's decidable.

## The questions

Take a control system
$$
\dot x = f(x) + \sum_{j=1}^m u_j\, g_j(x), \qquad f(0) = 0,
$$
with bounded controls. It is *small-time locally controllable* at the origin if, for every $T > 0$, the set of points we can reach from the origin in time at most $T$ contains a neighbourhood of the origin. So no matter how little time we're given, the controls can beat the drift in every direction.

For linear systems the Kalman rank condition settles this. For nonlinear systems there are sufficient conditions and necessary conditions, stated in terms of Lie brackets of $f$ and the $g_j$ at the origin, and there's a gap between them that has been open for decades. Two questions about that gap:

- **Finite determinacy.** Is STLC determined by finitely many terms of the Taylor series of the vector fields? Agrachev asked this in 1999, under the title "Is it possible to recognize local controllability in a finite number of differentiations?", and it's on Lewis's list of fundamental problems in geometric control theory. Dimensions one and two were classically resolved: there STLC is finitely determined, by a 1976 paper of Petrov.
- **Decidability.** Is there any algorithm at all that takes a system and tells us whether it's STLC?

I already had the hunch that STLC was undecidable on the broadest class of systems. Part of that came from some recent results. In September, Korda showed that Lyapunov stability of polynomial vector fields is undecidable, which settled a conjecture of Arnold. Then in October, Jun Liu here at Waterloo and his coauthors released two papers showing that global asymptotic stability of homogeneous polynomial vector fields is undecidable, and that global controllability of polynomial systems is undecidable too. So I gave my hunches, along with these papers, to Claude, and moved forwards.

After about a week of work, I came across two things.

## STLC is not finitely determined

The first is a counterexample to the finite determinacy of STLC. It lives in dimension four, which leaves dimension three as the only case still open. (In dimension three I only have an example where the controls enter quadratically.)

The four-dimensional example is a family of seven polynomial vector fields. There's also an eight-dimensional version of the familiar form $\dot x = f(x) + Bu$, which I find easier to stare at:
$$
\begin{gathered}
\dot\lambda = \ell, \quad \dot\ell = u_1, \quad \dot n = r, \quad \dot r = u_2, \quad \dot m = v, \quad \dot v = u_3, \quad \dot e = u_4, \\[4pt]
\dot y = e^2m^2\lambda^4\big(\lambda^3 - (n-\lambda)^2\big) - \big(\lambda^3 v + m(\lambda - n)\,r\big)^2 - \ell^2n^2 .
\end{gathered}
$$
The first seven states are just integrators that we can steer however we like. The last state $y$ adds up a reward (the first term) minus two penalties (the squares).

This system is STLC, but only barely. In the $y$ direction, the points it reaches in time $T$ stay within $e^{-1/(2T^2)}$ of the origin, which is smaller than every power of $T$. No Taylor polynomial can see something that small: for every $N$, subtracting the single monomial $\lambda^{2N}$ from the last equation gives a system with the same Taylor polynomial of order $2N - 1$ that is *not* STLC.

The idea is that the penalties force the motion to follow the leaves of a foliation whose first integral is transcendental, and the reward is placed where the leaves come exponentially close to the origin. The controls can follow a leaf exactly, so the reward does get collected. But it's exponentially small, and any motion that cuts across the leaves pays more in penalties than it earns.

This answers two of Agrachev's questions in the negative in every dimension from four up. STLC can't always be recognized from a Taylor polynomial, and the reachable sets don't have to contain a ball whose radius is a power of the time.

**Paper:** [Small-time local controllability is not finitely determined (PDF)](stlc/stlc_not_finitely_determined.pdf)

## STLC is undecidable

The second is a paper showing that STLC is undecidable for control systems. For every polynomial $D$ with integer coefficients there is an explicit polynomial control system $\Sigma_D$, of the form $\dot x = f(x) + Bu$ with integer coefficients, such that
$$
\Sigma_D \text{ is STLC at the origin} \iff D \text{ has an integer zero}.
$$
Whether a polynomial has an integer zero is Hilbert's tenth problem, and by the theorem of Davis, Putnam, Robinson and Matiyasevich no algorithm can decide that. So no algorithm can decide STLC either, and this is already true for systems with 71 states and 36 controls.

More than that, the systems that are *not* STLC can't even be listed by an algorithm. Here's one way to read this. A necessary condition for STLC that we can actually check is a way of listing systems that fail to be STLC. So no computable collection of necessary conditions will ever catch all of them.

The idea of the proof is to make the controller count. Each unknown of $D$ is represented by a point that the controls drive around a triangle, and the value of the unknown is the number of times it goes around: a winding number. The size of the triangle is itself a state, so all of this fits into an arbitrarily small neighbourhood of the origin and an arbitrarily short time. Motion that leaves the sides of the triangle is penalized, and a reward is paid out when $D$ of the counts is close to zero.

If $D$ has an integer zero, we go around the right number of times and collect the reward. If it doesn't, the reward can only be reached by cheating, that is by landing on a count that isn't an integer. The key lemma shows that cheating costs a penalty inversely proportional to the elapsed time, while the reward is at most proportional to it. In small time the penalty wins.

A variation of the construction gives the same for asymptotic controllability to the origin: when $D$ has no integer zero, no feedback law of any kind stabilizes the system.

**Paper:** [Small-time local controllability is undecidable (PDF)](stlc/stlc_undecidable_v2.pdf)

## On transparency

Both of these have Lean certificates that I've checked over. However, I'm not comfortable releasing the Lean code until I have no shadow of a doubt that it's correct.

But in this new age of AI applied to research, I believe the best mode of operation is total transparency in your work, and that being secretive about it is not the correct path forwards. So I'm going to try to be maximally transparent and just upload the PDFs of these papers, with the caveat that I don't fully understand them yet. To my eyes, they look correct.

A few things you should know when reading them. The constructions, the proofs and the text were produced by Claude, in conversations where I posed the problems and gave it my hunches, and each paper ends with a declaration saying so. Those declarations were written before the Lean work, so they still say that nothing has been formalized. Neither paper has been peer reviewed. And the claim that Agrachev's questions were open rests on his 1999 problem statement and on a literature search, so it's possible that I've missed something. If you find a mistake, I'd really like to hear about it.

## Where do we go from here?

There are a few directions. What I think these results are really telling us is that the class of systems we currently study is too broad. If something as basic as local controllability can't be decided by any algorithm, and can't be read off from any finite piece of the Taylor series, then we should be thinking about the correct definitions of controllability and stabilizability, and about what a control system actually is. That's what I'll begin to think on now.

Perhaps I'll publish these results sometime in the future. But if not, that's fine.

## References

- A. A. Agrachev, "Is it possible to recognize local controllability in a finite number of differentiations?", in *Open Problems in Mathematical Systems and Control Theory*, Springer (1999).
- F. Bullo and A. D. Lewis, *Geometric Control of Mechanical Systems*, Springer (2005).
- M. Korda, "Lyapunov stability of polynomial vector fields is undecidable", [arXiv:2609.22058](https://arxiv.org/abs/2609.22058) (2026).
- A. D. Lewis, "Fundamental problems in geometric control theory", *Proceedings of the 51st IEEE Conference on Decision and Control* (2012).
- J. Liu and I. O. Shevchenko, "Controllability of polynomial systems is undecidable and not recursively enumerable", [arXiv:2610.26832](https://arxiv.org/abs/2610.26832) (2026).
- N. N. Petrov, "Local controllability", *Differentsial'nye Uravneniya* 12 (1976).
- I. O. Shevchenko, J. Liu and X. Liu, "Global asymptotic stability of homogeneous polynomial vector fields is undecidable", [arXiv:2610.12434](https://arxiv.org/abs/2610.12434) (2026).
