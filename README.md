# Honey Bee Colony Dynamics Model

Mathematical model and numerical simulation code for honey bee colony dynamics under disease transmission, using a compartmental SIRS-type framework.

## Overview

This repository contains the model equations, equilibrium and bifurcation analysis, and numerical simulations for the manuscript titled "Mathematical Modeling and Analysis of Honey Bee Viral Disease Transmission with Immigration". The model tracks honey bee colonies across three epidemiological classes and examines how transmission, recruitment, mortality, and recovery parameters shape long-term colony behaviors.

## Model

Let $H_S(t)$, $H_I(t)$, and $H_R(t)$ denote the numbers of susceptible, infected, and recovered honey bee colonies at time $t$. The dynamics are governed by the following system of ordinary differential equations:

$$
\begin{aligned}
\frac{dH_S}{dt} &= \pi_S + \theta + \omega H_R - (\lambda + \mu_S) H_S \\
\frac{dH_I}{dt} &= \pi_I + \lambda H_S - (\mu_I + \mu_d + \delta) H_I \\
\frac{dH_R}{dt} &= \delta H_I - (\omega + \mu_R) H_R
\end{aligned}
$$

### Parameters

| Symbol | Description | Units |
|---|---|---|
| $\pi_S$ | Recruitment rate of susceptible colonies | [units] |
| $\pi_I$ | Recruitment rate of infected colonies | [units] |
| $\theta$ | [Describe, e.g., additional inflow into the susceptible class] | [units] |
| $\lambda$ | Force of infection (transmission rate) | [units] |
| $\mu_S$ | Natural mortality rate of susceptible colonies | [units] |
| $\mu_I$ | Natural mortality rate of infected colonies | [units] |
| $\mu_d$ | Disease-induced mortality rate | [units] |
| $\mu_R$ | Natural mortality rate of recovered colonies | [units] |
| $\delta$ | Recovery rate from infected to recovered | [units] |
| $\omega$ | Rate at which recovered colonies lose immunity and return to the susceptible class | [units] |


## Requirements

- MATLAB R2025a
- MatCont 7p1, if bifurcation continuation is used


## Reproducing the Results

Running `Fig2.m, Fig3.m, and Fig4.m` regenerates every figure in the manuscript.


## Contact
- Welearegay Haftu Tesema
- Faculty of Mathematics and Statistics 
- Mekelle University, Tigray, Ethiopia
- welearegay.haftu@mu.edu.et
