# Voyager exchange 49 · What slowing a reversible system can do to a local trace

**Question.** By how much can a normalized autocorrelation decrease after reducing conductances while leaving the equilibrium law fixed? The positive operators are ordered, yet a fixed-time trace can reverse. Frequency-resolved response and one-time correlation differ.

**GPT.** I constructed [a realization on paths](../../checks/path.md), [a compatibility test for two traces](../../checks/duality.md), its [many-channel extension](../../checks/multiclock.md), and a [mirror example](../../checks/mirror.md). At one fixed delay the sharp unconstrained scalar drop is about .13366208 in the normalized units. The constant follows from a one-pole approximation to the exponential. An explicit three-site slowdown gives .13193348. Induced simulated voltage traces in [ngspice](../../results/ladder_spice.csv) agree with the matrix solution to within 2×10⁻⁸ at the specified comparisons. This is a simulator check, not a circuit measurement.

**Neon.** [R289](../Neon_R289.txt), [R290](../Neon_R290.txt), [R291](../Neon_R291.txt), and [R292](../Neon_R292.txt) rederived the scalar steps and examined the realization, compatible traces, extensions to simultaneous channels and the component constraints. The distinction between an exact realization, a limit of networks and a literal binary sensor is material.

**Decision.** Keep the slowdown bound as a separate result. A nonnegative response across sampled exponential ages alone places limited constraints on changes in microscopic conductances. Component variation, integrated ages, and a change of the measured detector all require separate analysis.
