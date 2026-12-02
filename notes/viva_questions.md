# Questions to rehearse

Try answering these without reading the slides first.

1. Why does the explicit limit change from r<=1/2 to r<=1/4 in two dimensions?
2. Why is a low-frequency sine wave a poor test for the stability boundary?
3. Derive both time updates from U'=A U+F. Which terms use the new time level?
4. What is a boundary value in your array representation? Why are there (N-1)^2 unknowns?
5. Why can CN have decreasing energy and still produce negative temperature?
6. Does a negative eigenmode multiplier always imply negative nodal values? Explain the distinction.
7. How do we know that a measured spatial order is not contaminated by time error?
8. Why is simply refining dt and h together insufficient to identify separate orders?
9. Derive the manufactured source. Why is its spatial differentiation exact?
10. Why does this forced verification problem still test a solver intended for an unforced model?
11. What does 'L2 error' mean in this project? Is it a continuous integral?
12. Should total heat stay constant with zero-temperature walls? Where can it go?
13. What does the single-node spike test establish, and why is it not a refinement experiment?
14. What work is included in the timings? How often is CN factorized?
15. What does 'matched accuracy' mean if the actual errors differ?
16. Could cancellation between time and space errors affect the fastest candidate?
17. Why does two-dimensional geometry qualify as depth while an implicit comparison alone does not?
18. What would change with nonzero/time-dependent boundary data or unequal grid spacings?

Suggested priority for the team: questions 1, 5, 7, 9, 14 and 16. Any member
unable to explain them should work through `notes/mathematics.md` before the viva.
