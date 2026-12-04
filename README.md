# An extreme-value approach to measuring inequality

## Abstract
A large class of inequality indices shares a common property: the non-discrimination between different tail behaviours. This may lead to a misleading, or at least incomplete, interpretation of the inequality, particularly in the case of heavy-tailed distributions. To overcome this problem}, a new approach to measuring inequality is first introduced, based on the inequality among the excesses and called the Excess inequality curve (EIC). Besides, a tail inequality index is defined as the left-hand behaviour of the EIC. As well as verifying the axioms of such a measure, it has the ability to discriminate between tail behaviours, more precisely, between different extreme-value indices.  
Second, an EIC estimator and two tail inequality estimators are proposed, for which the asymptotic properties are established. These estimators are compared theoretically and through simulations. Finally, the usefulness of this new approach to inequality measurement is demonstrated on two real-world data sets.

## Usage 
Do not forget to install the required packages.

## To reproduce the simulations part (Section 5)

Download 'EIC_TEG_realdata_and_simulations.R' and execute the following sections of the script to reproduce Figures 4 et 5.

1. General statistical functions
2. Simulations

## To reproduce the real data part (Section 6)

### Step 1: Prepare the data
Download and execute 'Real_data_preparation.R' This script prepares the data sets required for the real data analysis and saves them in .rds format. It consists of two main parts:

1. CO2 emissions and GDP-based carbon intensity world countries

The data preparation relies on the EDGAR (Emissions Database for Global Atmospheric Research) 2025 dataset, published by the European Commission's Joint Research Centre (JRC).

Source: Crippa, M., Guizzardi, D., Pagani, F., Banja, M., Muntean, M., et al. (2025). GHG emissions of all world countries - 2025 Report. Publications Office of the European Union, Luxembourg.
DOI: https://doi.org/10.2760/9816914
Dataset: EDGAR_2025_GHG (2025)
Download page: https://edgar.jrc.ec.europa.eu/report_2025#data_download

The original Excel workbook used is 'EDGAR_2025_GHG_booklet_2025.xlsx'. Two worksheets are required: 'GHG_per_GDP_by_country': GHG emission intensity per GDP and 'GHG_totals_by_country': total GHG emissions by country.

The script prepares the GHG emissions relative to GDP used in Subsection 6.1 and saves the resulting data set as 'CO2perGDP_2024_final.rds'.

2. Synthetic income data sets

The synthetic income data sets for the different countries are provided by the Expectrem R package available at https://github.com/AntoineUC/Expectrem.

The script prepares the income data sets used in Subsection 6.2 and saves the resulting data set for each country as 'country.rds'.

### Step 2: Run the analysis
Once the data preparation is complete, download 'EIC_TEG_realdata_and_simulations.R' and execute the following sections of the script:

3. Real data: GHG per GDP
   
Reproduces results presented in Subsection 6.1 and Figure 6.

5. Real data: Incomes
   
Reproduces results presented in Subsection 6.2, Table 2 and Figure 7.

### Additional information

The R code is extensively commented and guides the user through each step of the analysis. In particular, instructions are provided to facilitate modifications of the parameter alpha considered in the EIC and the inequality indices.

**References**:

- J. El-methni, S. Girard & P. Laveur, "An extreme-value approach to measuring inequality",
- A. Usseglio-Carleve. Expectrem: Bias-reduced estimation of extreme value index and extreme quantiles, expectiles and Expected Shortfalls, 2026. R package version 0.1.0. Available at https://github.com/AntoineUC/Expectrem.
- M. Crippa, D. Guizzardi, F. Pagani, M. Banja, M. Muntean, R. Quadrelli, A. Risquez Martin,
P. Taghavi-Moharamli, G. Grassi, S. Rossi, J. Melo, D. Oom, A. Branco, M. Suarez Moreno,
J. Sedano, F. San-Miguel, G. Manca, E. Pisoni, and F. Pekar. Ghg emissions of all world countries –
jrc/iea 2025 report. Technical report, European Commission, Joint Research Centre, Luxembourg,
2025.

![image alt="image" width="10%" height="auto"](EIC_income.png)


<div align="center">
<i> EIC estimates associated with the excess Gini index estimator on income data sets (see Subsection 6.2). Synthetic European incomes: Austria (red), Belgium (blue), Finland (green), France (purple), Greece (orange), Italy (black) and Netherlands (pink). African incomes: Namibia (grey) and South Africa (light blue).</i>
</div>
