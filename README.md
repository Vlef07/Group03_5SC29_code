Possible project approach: https://claude.ai/artifact/LnFdWfjgLcbzmMj2BxUKRx

# Project description

Analyse the assigned dataset using as many of the tools presented in the course as possible (e.g., characterization of the data as stochastic processes, correlation and spectral analysis, linear filtering and ARMA modelling, estimation, optimal and Kalman filtering), based on the theoretical and practical knowledge acquired during lectures, tutorials, and self-study.

Deadline:
Poster design and code – Jan 12th

Rubric:
1.	Correctness of methods and their use.
2.	Understanding of the methods.
3.	Breadth of the course tools employed and design abilities.
4.	Clarity of the poster and of its presentation.
5.	Participation and punctuality in answering questions during the poster session.

# Data description & suggestions
## A battery under load
When the voltage drops, how much charge has the battery actually lost?
A Panasonic cell was put through driving cycles while current and voltage were recorded. A sudden demand for current and a long discharge can both lower voltage, but they act on different time scales.
Suggestions for exploring and analysing the data
1)  Select a drive cycle and check the units and sign of the current.
2)  Study how voltage varies over the discharge.
3)  Compare periods of heavy load, light load and rest.
4)  Explore how quickly voltage responds to a change in current.
5)  Try estimating charge removed by integrating current over time.
   
**Techniques you could try**
Use averaging to summarise the voltage response to comparable current steps. Use numerical integration of current to estimate charge removed.
You can also explore the data in a different way or pursue another analysis. It is up to you.
