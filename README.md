# Variable Selection in Functional Linear Concurrent Regression: Article Presentation 

### :round_pushpin: ENSAI
### Team members: [Jinal Pawar](https://github.com/jinalpawar), [Gianluca Fiorini](https://github.com/gianlufiorini)

****

In this presentation, we go over a research paper detailing variable selection methods for functional data. Namely, group Lasso, group SCAD and group MCP. 

Our presentation covers below topics:

1. Theory introduction
2. Proof and reasonings
3. Simulation study
4. Real-life dataset: Calcium intake versus absorption study with pseudocovariates
5. Our implementation of the proposed methods on a real-life dataset: Canadian weather variables
6. Real-life dataset: Fisheries Footprint 

****

The implementation is carried out in R and the presentation is written in quarto. The repository is organized as follows:

- `scripts` holds code implementation
    - `getting_data.R` fetches Canadian Weather data
    - `varselect.R` contains original authors' code for variable selection methods and preprocessing without prewhitening
    - `analysis.R` carries out two experiments - pseudocovariates with and without correlation with independent variable of interest - and compares results

- `presentation.html` holds the slides
- `images` holds graphs from original paper + results from our experiments
- `data` holds the Canadian Weather dataset file (CSV)
- `calcium_implementation` holds original paper's calcium dataset variable selection implementation
- `original-paper` holds assets from the original paper (graphs, LaTEX file, etc.)


