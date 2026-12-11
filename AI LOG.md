# AI LOG — Electromagnetic Theory (TEM) Project

This log documents the AI-assisted conversations used to develop the numerical simulations and design, execute, and evaluate the physics traps.

## Part I — Simulation A

**AI:** ChatGPT (OpenAI)  
**Conversation:** [Simulation A](https://chatgpt.com/share/6b1c2f12-3170-83e8-b722-8c4ef77d04f5)

Contributed to the selection of initial conditions, the implementation of numerical integration using `solve_ivp`, and the visualization of the charge trajectory and Poincaré cone. It also supported the verification of conserved quantities and the convergence analysis for different integration tolerances.

## Part II — Simulation B

**AI:** ChatGPT (OpenAI)  
**Conversation:** [Simulation B](https://chatgpt.com/share/6b1c2f1c-3884-83e9-aa1a-b2d2bb3a8daa)

Provided the initial Python code for calculating electromagnetic field angular momentum through numerical volume integration. It helped explain the physical configuration, Riemann-sum approximation, integration grid, integrand, vector components, and convergence tests with respect to grid resolution and integration cutoff.

## Part III — Physics traps

### Physics trap design and analysis

**AI:** ChatGPT (OpenAI)  
**Conversation:** [Physics traps design](https://chatgpt.com/share/6b1c2f27-f12c-83e9-aa4e-aad2bdf666cb)

Supported the development of two physics traps based on the charge–monopole system and its analogies. The conversation was used to formulate prompts, establish analytical benchmarks, identify errors in external AI responses, and develop follow-up prompts to test and correct those errors.

### First physics trap — Gemini

**AI:** Gemini (Google)  
**Conversation:** [Gemini experimental runs](https://share.gemini.google/PilzVvlmPZUk)

Served as the tested AI for the reversed charge–monopole configuration. The successive prompts examined the generalized Lorentz force, conserved angular momentum, Poincaré cone orientation, and signed azimuthal angular velocity in different reference frames. The responses exposed errors in the analysis of azimuthal circulation.

### Second physics trap — Claude

**AI:** Claude (Anthropic)  
**Conversation:** [Claude experimental runs](https://claude.ai/share/ff2b2a8b-de2b-4c6b-aa59-68d3758a789f)

Served as the tested AI for electromagnetic angular momentum in a charge–charge system. Claude initially proposed an incorrect field angular momentum and conservation law. A follow-up prompt requesting direct integration led it to correct its result and establish that the field angular momentum about the stationary charge vanishes within the quasi-static approximation used.

---

**Documentation note:** The descriptions are based on the exported conversation transcripts. The shared URLs were supplied by the project author and have not been independently tested for accessibility. Exact model versions are not specified in this log.
