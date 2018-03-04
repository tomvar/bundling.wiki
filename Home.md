# Goal 
The goal of the package is to find the optimal pricing scheme for bundling.

## Step 1 The simulation of the reservation prices  

The crucial stage of the simulation is to obtain the sample of the reservation prices from a two-dimensional distribution which can model a wide range of the possible price behaviors. For this purpose, we utilize the random samples from the various copula functions families with the different marginal distributions. The formal definition of the copula function  can be found in Nelsen (2013). Here we present a set of visualization for the first simulation in which:
* we used the Gaussians (Normal), Frank, Clayton, and Gumbel copulas to model the different types of the dependencies and the different degrees of the dependency measures 
* we used the combinations of the marginal beta distributions to model the different prices behavior 
The presented visualizations give a good intuition about i) the properties of the copula functions, ii)  the behavior of the prices generated in the research.  Based on the presented R-CRAN codes one can repeat and extend these simulations.

### Why copulas?
For simplicity, one can treat a copula as a joint distribution of the random variables. But by using a copula function one can define independently: 
* the various types of the dependencies between the variables 
* the type of each marginal distribution and their parameters
This feature is very useful and cannot be found in a typical multivariate distribution. For example: in the Gaussian (Normal) copula the dependency between the variables are defined with a matrix of Pearson correlation coefficients. The copula extracts the dependency structure and “glues” (couple) it with any marginal distributions. If one couple the normal marginal distributions, one obtains the properties of the standard multivariate normal distribution. But using the different types of margins, one obtains the joint distribution, which cannot be described by the standard multivariate distribution. 
To show the difference in copulas with regard to the marginal distributions, use R code sections 0 and 1 (Code 1). One can compare: i) the normal copulas with the normal margins (multivariate normal distribution), ii) the normal copula and the uniform margins. In the simulation, one can change the correlation parameter ρ and the parameters of the marginal distributions. [Copy it to open the script in R-studio and then run a section by section.]

![wiki1 ](https://github.com/tomvar/bundling/blob/master/wiki/3.png)

```{r , echo=FALSE}
############# Copula function behavior Example code  #############
# To load of required packages select the Section 0 and run (only once) 
# Run the examples of copula function in one section and change the parameters 

############ Section 0 #######################################
###### Check, installation and loading of required packages ##########
requiredPackages = c( "copula", "VineCopula") # list of required packages
for(i in requiredPackages){
  if(!require(i,character.only = TRUE)) install.packages(i)
  library(i,character.only = TRUE) } 
############# END Section 0 ##################################

############# Section 1a ######################################
############ Normal copula with normal and normal marginal distributions
N <- 2000 
rho<- 0.7 # correlation coeficient 
copula.r1.r2 <- mvdc(normalCopula(rho, dim = 2), 
                     margins=c("norm","norm"),
                     paramMargins=list(list(0.2,0.2),list(0.2,0.2))) 
r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))

# Graph 
par(mfrow=c(2,2))
par(mar=c(2,2,5,0))
hist <- hist(r1.r2[,1], xlab="r1", ylab="", main="Distribution of r1" )
par(mar=c(1,0,2,0))
persp(copula.r1.r2, dMvdc, xlim = c(0, 0.4), ylim = c(0, 0.4), ticktype = "simple", xlab="r1", ylab="r1", main="PDF" )
par(mar=c(2,2,5,0))
plot(r1.r2, main="Scatterplot", xlab="r1", ylab="r2")
hist <- hist(r1.r2[,2], xlab="r2", ylab="", main="Distribution of r2" )

############# Section 1b ################################
############ Normal copula with uniform and uniform marginal distributions
N <- 2000 
rho<- 0.3 # correlation coefficient 
copula.r1.r2 <- mvdc(normalCopula(rho, dim = 2), 
                     margins=c("unif","unif"),
                     paramMargins=list(list(0,1),list(0,1))) 
r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))
# Graph 
par(mfrow=c(2,2))
par(mar=c(2,2,5,0))
hist <- hist(r1.r2[,1], xlab="r1", ylab="", main="Distribution of r1" )
par(mar=c(0,0,1,0))
persp(copula.r1.r2, dMvdc, xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1), ticktype = "simple", xlab="r1", ylab="r1",  main="PDF" )
par(mar=c(2,2,5,0))
plot(r1.r2, main="Scatterplot", xlab="r1", ylab="r2")
hist <- hist(r1.r2[,2], xlab="r2", ylab="", main="Distribution of r2" )
title("Normal copula", outer=TRUE) 
############# END Section 1 ###############################
```
Three Archimedean copulas: the Frank, Clayton and Gumbel copulas differ then the Gaussians copulas in the representation of the dependency of the reservation prices r1, r2. The dependency between the marginal distributions is measured by one parameter. Three Archimedean copulas use different than linear Pearson correlation dependency measures. The Gumbel, Clayton and Frank copulas exhibit the significant differences in their proprieties. Thus their direct comparison is difficult. 

The Clayton copula has an asymmetric degree of the dependence τ between the variables, i.e., an increase of the prices is accompanied by an increase in the relationship between the valuations. It is more likely that people with the high valuation of y1 will also highly value y2. On the other hand, a decrease in the valuations lowers the dependence between them. This means that the high-value customers are more homogeneous than the customers with the low valuations. The Gumbel copula also introduces an asymmetric dependence between the variables, but of the reverse relation to the Clayton copula. The customers with the lower prices are more homogeneous in their valuations than the customers with, the higher valuations. The Frank copula may be a benchmark to compare these two types of copulas because both negative and positive dependences are symmetric. The Gumbel copula models only a positive dependence, while the Frank and Clayton copulas model them both. Clayton copula for the parameter τ=-1 shows a perfect negative dependence similar to the Gaussian copula for ρ=-1. For τ∈[-1,0) the distribution of prices remains unintuitive. For the reservation prices (r1, r2) close to 0, there are no observations, and there exists a convex function, which cuts off the areas with and without observations. 

![w2](https://github.com/tomvar/bundling/blob/master/wiki/4.png)

![w3](https://github.com/tomvar/bundling/blob/master/wiki/5.png)

To obtain the interpretable and negative dependence for the Clayton and Gumbel copulas, we use the rotated 900 versions of them. 

![w6](https://github.com/tomvar/bundling/blob/master/wiki/6.png)

Finally, the prices r1 and r2 were generated with the copulas with the varying dependency parameters: i) Gaussian ρ∈[-1,1] ii) Frank τ∈[-10,10]\\{∅} , iii) rotated Gumbel τ∈[-6, 1] and Gumbel τ∈[1,6] iv) rotated Clayton τ ∈[-6,0] and Clayton τ ∈(0,6].

###Why beta distributions?

With two marginal beta distributions of the different degrees of the dependency, one can model the all possible variants of the consumer segmentation for a two product case. The beta distribution is very flexible. The combination of the parameters α and β give all possible behaviors of the prices.  The graph below shows the all used distributions.

![](https://github.com/tomvar/bundling/blob/master/wiki/7.png)

![](https://github.com/tomvar/bundling/blob/master/wiki/8.png)

For each copula, we have analyzed 22 different combinations of the marginal beta distributions. Generated r1 and r2 were defined at [0,1], but their behavior can reflect the entire spectrum of the possible price relationships. For better visualization, we create an animation. One can create an own animation by running R script Code 2. The results will be saved as an HTTP file Animation.http. 

![](https://github.com/tomvar/bundling/blob/master/wiki/9.png)

References for copula functions

The most comprehensive introduction to copula functions:
* Nelsen, R. B. (2013). An introduction to copulas (Vol. 139). Springer Science & Business Media. 

The R packages used to create the simulation:
* copula 
Yan, J. (2007). Enjoy the joy of copulas: with a package copula. Journal of Statistical Software, 21(4), 1-21.
Kojadinovic I, Yan J (2010b).  Modeling Multivariate Distributions with Continuous Margins Using the copula R Package. Journal of Statistical Software, 34 (9),  1–20. 
* VineCopula 
Schepsmeier, U., Stoeber, J., Brechmann, E. C., Graeler, B., Nagler, T., Erhardt, T., …& Killiches, M. (2017). Package ‘VineCopula’.
Brechmann, E., & Schepsmeier, U. (2013). Cdvine: Modeling dependence with c-and d-vine copulas in r. Journal of Statistical Software, 52(3), 1-27.
* Animation
Xie, Y. (2013). animation: An R package for creating animations and demonstrating statistical methods. Journal of Statistical Software, 53(1), 1-27.

## Step 2 Finding optimal strategies – bundling R-CRAN package

Function Cost.Bundle() generates the value of the cost function. Arguments of this command are: 
* n1, n2 size of production of goods y1 i y2, 
* the scale parameter α, for α <1 technology exhibits the economies of scale of production, for α> 1 there are diseconomies of scale. 
* the scope parameter β. Values of this parameter should be in the range [0.5, 1.0] per analogy to the values in the analysis of consumption by Venkatesh & Kamakura (2003), 
* c1 and c2 are the stand-alone costs of producing the unit of product y1 and y2. For the α = 0 and β = 0, c1, c2 are the marginal cost of production.
* FC is the fixed cost of production. For simulation with non-zero costs, value of this parameter is set in an arbitrary manner after carrying out a series of simulation experiments. The value of the fixed should be optimal for visualization of the relationship between the properties of the cost function and profitability of individual pricing strategies.

Output of this function is the value of the total cost TC of production y1 = n1 and y2 = n2 in form: 
TC=FC+[ (1-β_12 )( c_1 n_b1^ +c_2 n_b2^  )+( c_1 n_s1^  )+(c_2 n_s2^  )]^(1-α)	

Functions Profit.PC(), Profit.PB() and Profit.MB() can find the value of the costs, profits and consumer surplus for given strategy. These functions also calculate the volume of demand for given sets of prices. Input data are for the three strategies: single price or set of prices (p1, p2) in Pure Components (PC) strategy, price (pb) in Pure Bundling (PC) strategy or set of prices (p1, p2, pb) for Mixed Bundling (MB) and other parameters: i) distributions of reservations prices (r1, r2), ii) parameters of the cost function, iii) the degree of contingency parameter θ. 

Arguments for this command are:
* A vector of reservation prices (r1, r2) (generated or real data). Because of the computational procedures and quality visualization in conducted simulations the distribution of reservation prices was assumed to be in the range [0,1]. Simulation uses mainly the scaled Beta distributions and uniform distributions in this range. For normal distribution value of parameters (mean μ and standard deviation σ) were determined so that the majority of observation can be found in given range. 
* Price or set of prices for given strategies (p1, p2), (pb) or (p1, p2, pb),
* All parameters of the cost function, 
* Parameter θ of the degree of contingency of goods,
The results of this function are:
* Profit and total cost of the company, 
* Consumer surplus as the difference between reservation prices and the prices contained in the given set of prices, 
* Vector of reservation prices for consumers who have not bought the desired goods at a given set of prices,
* Vector of reservation prices for consumers who bought y1 for strategy PC, MB, 
* Vector of reservation prices for consumers who bought y2 for strategy PC, MB, 
* Vector of reservation prices for consumers who bought both y1 and y2 for strategy PC,
* Vector of reservation prices for consumers who bought the bundle for strategy PB or MB.

Functions Prices.PC(), Prices.PB() and Prices.MB() generate vectors of set of prices (p1, p2), (pb) or (p1, p2, pb), which are all possible combinations of prices obtainable from a given price range [p1,min, p1,max], [p2,min, p2,max], [pb,min, pb,min] and the step defining the smallest division into monetary units.

Functions Max.Profit.PC(), Max.Profit.PB() and Max.Profit.MB() find the set of prices which maximizes the profit for a given strategy, for given distribution of reservation prices (r1, r2), vector of set of prices (p1, p2), (pb) or (p1, p2, pb) generated with Prices.PC(), Prices.PB() and Prices.MB() functions, parameters of the cost function and parameter θ for the degree of contingency of goods. Inputs in these functions are the same as in the case of Profit.PC(), Profit.PB() and Profit.MB() functions, except that instead of a single set of prices, one gives a vector comprising all possible sets of prices generated by the Prices.PC(), Prices.PB() and Prices.MB() functions. The results of these function are: selected results of the functions Prices.PC(), Prices.PB() and Prices.MB() calculated for sets of prices (p1, p2), (pb) or (p1, p2, pb) that maximize the company's profits. To avoid the ambiguity, i.e. the same profit for few different sets of prices, a decisive criterion is a higher level of consumer surplus. Reaching the same level of profit, monopolist will choose this set, which gives greater consumer surplus. .PC(), Max.Profit.PB() and Max.Profit.MB() find the set of prices which maximizes the profit for a given strategy, for given distribution of reservation prices (r1, r2), vector of set of prices (p1, p2), (pb) or (p1, p2, pb). The results of these function are: selected results of the functions Prices.PC(), Prices.PB() and Prices.MB() calculated for sets of prices (p1, p2), (pb) or (p1, p2, pb) that maximize the company's profits. To avoid the ambiguity, i.e. the same profit for few different sets of prices, a decisive criterion is a higher level of consumer surplus. Reaching the same level of profit, monopolist will choose this set, which gives greater consumer surplus.

### Vizualization of the Finding optimal strategies – bundling R-CRAN package Code 3

![](https://github.com/tomvar/bundling/blob/master/wiki/10.png)

## Code 1 

```{r , echo=FALSE}
############# Copula function behavior  #############
# To load of required packages select the Section 0 and run (only once) 
# Run the examples of copula function in one section and change the parameters 

############ Section 0 #######################################
###### Check, installation and loading of required packages ##########
requiredPackages = c( "copula", "VineCopula") # list of required packages
for(i in requiredPackages){
  if(!require(i,character.only = TRUE)) install.packages(i)
  library(i,character.only = TRUE) } 
############# END Section 0 ##################################

############# Section 1a ######################################
############ Normal copula with normal and normal marginal distributions
N <- 2000 
rho<- 0.7 # correlation coeficient 
copula.r1.r2 <- mvdc(normalCopula(rho, dim = 2), 
                     margins=c("norm","norm"),
                     paramMargins=list(list(0.2,0.2),list(0.2,0.2))) 
r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))

# Graph 
par(mfrow=c(2,2))
par(mar=c(2,2,5,0))
hist <- hist(r1.r2[,1], xlab="r1", ylab="", main="Distribution of r1" )
par(mar=c(1,0,2,0))
persp(copula.r1.r2, dMvdc, xlim = c(0, 0.4), ylim = c(0, 0.4), ticktype = "simple", xlab="r1", ylab="r1", main="PDF" )
par(mar=c(2,2,5,0))
plot(r1.r2, main="Scatterplot", xlab="r1", ylab="r2")
hist <- hist(r1.r2[,2], xlab="r2", ylab="", main="Distribution of r2" )

############# Section 1b ################################
############ Normal copula with uniform and uniform marginal distributions
N <- 2000 
rho<- 0.3 # correlation coefficient 
copula.r1.r2 <- mvdc(normalCopula(rho, dim = 2), 
                     margins=c("unif","unif"),
                     paramMargins=list(list(0,1),list(0,1))) 
r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))
# Graph 
par(mfrow=c(2,2))
par(mar=c(2,2,5,0))
hist <- hist(r1.r2[,1], xlab="r1", ylab="", main="Distribution of r1" )
par(mar=c(0,0,1,0))
persp(copula.r1.r2, dMvdc, xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1), ticktype = "simple", xlab="r1", ylab="r1",  main="PDF" )
par(mar=c(2,2,5,0))
plot(r1.r2, main="Scatterplot", xlab="r1", ylab="r2")
hist <- hist(r1.r2[,2], xlab="r2", ylab="", main="Distribution of r2" )
title("Normal copula", outer=TRUE) 
############# END Section 1 ###############################

############# Section 2 ####################################
############# Frank copula with beta marginal distributions 
N <- 5000 
tau <- 2 
copula.r1.r2<-mvdc(frankCopula(tau),
                   margins=c("beta", "beta"),
                   paramMargins=list(list(5,2), list(2,2)))
r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))
# Graph 
par(mfrow=c(2,2))
par(mar=c(2,2,5,0))
hist <- hist(r1.r2[,1], xlab="r1", ylab="", main="Distribution of r1" )
par(mar=c(0,0,1,0))
persp(copula.r1.r2, dMvdc, xlim = c(0, 1), ylim = c(0, 1), ticktype = "simple", xlab="r1", ylab="r1",  main="PDF")
par(mar=c(2,2,5,0))
plot(r1.r2, main="Scatterplot", xlab="r1", ylab="r2")
hist <- hist(r1.r2[,2], xlab="r2", ylab="", main="Distribution of r2" )
title("Frank Copula", outer=TRUE) 
############# End Section 2 ##################################

############# Section 3a ##############################################
############# Gumbel copula (tau = 4 ) with marginal with marginal uniform distributions 
N <- 5000 
tau <- 4  
copula.r1.r2 <- mvdc(gumbelCopula(tau), 
                     margins=c("unif", "unif"),
                     paramMargins=list(list(0,1), list(0,1)))
r1.r2 <- rMvdc(N, copula.r1.r2)
# Graph 
par(mfrow=c(2,2), oma=c(0,0,2,0), mar=c(2,2,5,0))
hist <- hist(r1.r2[,1], xlab="r1", ylab="", main="Distribution of r1" )
par(mar=c(0,0,1,0))
persp(copula.r1.r2, dMvdc, xlim = c(0, 1), ylim = c(0, 1), ticktype = "simple", xlab="r1", ylab="r1",  main="PDF" )
par(mar=c(2,2,5,0))
plot(r1.r2, main="Scatterplot", xlab="r1", ylab="r2")
hist <- hist(r1.r2[,2], xlab="r2", ylab="", main="Distribution of r2" )
title("Gumbel Cipula", outer=TRUE) 

############# Section 3b ##############################################
############# Rotated 90' Gumbel copula (tau = - 4 ) with marginal uniform distributions 
N <- 5000 
tau <- - 4  
copula.r1.r2 <- mvdc(r90GumbelCopula(tau), 
                     margins=c("unif", "unif"),
                     paramMargins=list(list(0,1), list(0,1)))
r1.r2 <- rMvdc(N, copula.r1.r2)
# Graph 
par(mfrow=c(2,2), oma=c(0,0,2,0), mar=c(2,2,5,0))
hist <- hist(r1.r2[,1], xlab="r1", ylab="", main="Distribution of r1" )
par(mar=c(0,0,1,0))
persp(copula.r1.r2, dMvdc, xlim = c(0, 1), ylim = c(0, 1), ticktype = "simple", xlab="r1", ylab="r1",  main="PDF" )
par(mar=c(2,2,5,0))
plot(r1.r2, main="Scatterplot", xlab="r1", ylab="r2")
hist <- hist(r1.r2[,2], xlab="r2", ylab="", main="Distribution of r2" )
title("r90Gumbel", outer=TRUE) 

############# Section 4a ##############################################
############# Clayton copula (tau = 5 ) uniform marginal distributions
N <- 5000 
tau <- 4  
copula.r1.r2 <- mvdc(claytonCopula(5), 
                     margins=c("unif", "unif"),
                     paramMargins=list(list(0,1), list(0,1)))
r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))
# Graph 
par(mfrow=c(2,2))
par(mar=c(2,2,5,0))
hist <- hist(r1.r2[,1], xlab="r1", ylab="", main="Distribution of r1" )
par(mar=c(0,0,1,0))
persp(copula.r1.r2, dMvdc, xlim = c(0, 1), ylim = c(0, 1), ticktype = "simple", xlab="r1", ylab="r1",  main="PDF" )
par(mar=c(2,2,5,0))
plot(r1.r2, main="Scatterplot", xlab="r1", ylab="r2")
hist <- hist(r1.r2[,2], xlab="r2", ylab="", main="Distribution of r2" )
title(" Clayton Copula ", outer=TRUE) 
############# Section 3b ##############################################
############# Rotated 90' Clayton  copula (tau = - 5 ) with marginal uniform distributions 
N <- 5000 
tau <- 4  
copula.r1.r2 <- mvdc(r90ClaytonCopula(-5), 
                     margins=c("unif", "unif"),
                     paramMargins=list(list(0,1), list(0,1)))
r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))
# Graph 
par(mfrow=c(2,2))
par(mar=c(2,2,5,0))
hist <- hist(r1.r2[,1], xlab="r1", ylab="", main="Distribution of r1" )
par(mar=c(0,0,1,0))
persp(copula.r1.r2, dMvdc, xlim = c(0, 1), ylim = c(0, 1), ticktype = "simple", xlab="r1", ylab="r1",  main="PDF" )
par(mar=c(2,2,5,0))
plot(r1.r2, main="Scatterplot", xlab="r1", ylab="r2")
hist <- hist(r1.r2[,2], xlab="r2", ylab="", main="Distribution of r2" )
title("Rotated Clayton Copula ", outer=TRUE)
```
## Code 2

```{r , echo=FALSE}
###  Animation - Comparison of beta distributions #################
# To load of required packages select the Section 0 and run (only once)
###### Check, installation and loading of required packages #######
requiredPackages = c( "copula", "VineCopula", "animation") # list of required packages
for(i in requiredPackages){
  if(!require(i,character.only = TRUE)) install.packages(i)
  library(i,character.only = TRUE) }
################################################################### 
# Change the parameters in the selected section and run it
rho <-  - 0.7  # You can change the correlation coefficient rho 
###################################################################
y.factor11 <- c( seq(0.6,1.4, by = 0.2), rep(1.4, 4), seq(1.4,0.6 , by = -0.2), rep(0.6, 8) ) 
y.factor12 <- c( seq(0.6,1.4, by = 0.2), rep(1.4, 4), rep(1.4, 4), rep(1.4,4), seq(1.4,0.6 , by = -0.2)  )  
y.factor21 <- c( rep(0.6, 5), seq(0.7,1.4, by = 0.2),rep(1.4, 4), seq(1.4,0.6 , by = -0.2), rep(0.6,4) )
y.factor22 <- c( rep(0.6, 5), seq(0.7,1.4, by = 0.2), seq(1.4,0.6 , by = -0.2),rep(0.6,8))
y<- cbind(y.factor11,y.factor12,y.factor21,y.factor22)
iter.y <- length(y.factor11)
x <- seq(0.001, 0.999, length=2000)
N <- length(x)
# Loop of animation
saveHTML({
  ani.options(interval = 0.5, nmax = 30)
  for (j in 1:iter.y) {
    
    copula.r1.r2 <- mvdc(normalCopula(rho, dim = 2), 
                         margins=c("beta", "beta"),
                         paramMargins=list(list(y.factor11[j],y.factor12[j]), list(y.factor21[j],y.factor22[j])))
    r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))
    
    # Graph 
    par(mfrow=c(2,2), oma=c(0,0,2,0))
    par(mar=c(2,2,5,0))
    hist <- hist(r1.r2[,1], xlab="r1", ylab="", ylim = c(0,N/3) , main=paste0("r1 beta[",y.factor11[j],",",y.factor12[j],"]") )
    par(mar=c(1,0,2,0))
    persp(copula.r1.r2, dMvdc, xlim = c(0, 1), ylim = c(0, 1), ticktype = "simple", xlab="r1", ylab="r1", main="Copula" )
    par(mar=c(2,2,5,0))
    plot(r1.r2, main="Scatterplot", xlab="r1", ylab="r2")
    hist <- hist(r1.r2[,2], xlab="r2", ylab="", ylim = c(0,N/3),main=paste0("r2 beta[",y.factor21[j],",",y.factor22[j],"]") )
    title(paste("Combination No. = ", j), outer=TRUE) 
  }},htmlfile = "Animation.html", img.name = "beta_no", title = "Animation", description = "Comparison of beta distributions" )

```
## Code 3

```{r , echo=FALSE}
# You will obtain the visualisation of PC, PB and MB optimum strategies 
#
# You can check all possible combination of beta distribution and 
# all parameters of copula function used in the article

# To load of required packages select the Section 0 and run (only once) 
# Change the parameters in the selected section and run it

###### Section 0 ##################################################

###### Check, installation and loading of required packages #######
requiredPackages = c("devtools","foreach", "doParallel","copula",  "VineCopula" ) # list of required packages
for(i in requiredPackages){
  if(!require(i,character.only = TRUE)) install.packages(i)
  library(i,character.only = TRUE) } #

###### Check, installation and loading of required the package "bundling" from Github #######
if(!require("bundling",character.only = TRUE)) install_github("tomvar/bundling")
library("bundling")
###### End of Section 0 ##################################################



################# SECTION 1  #########################################################
################# Normal copula with beta marginal distributions ####################
################# Parameters of visualisation #########################################
################# You can change it ##################################################

N    <-  20000 # Number of observations 
No. <- 14     # Combinations of beta distributions 
rho <-  0.95    # Corelation of reserwation prices 
teta <-  0.0   # Parameter of degree of contingency of valuations (-) substitutes (+) complementary goods
c.1  <-  0 # Parameter of cost of y1 (MC1 for beta = 0, alfa = 0)
c.2  <-  0   # Parameter of cost of y2 (MC2 for beta = 0, alfa = 0)
beta <-  0   # Parameter of scope economics
alfa <-  0   # Parameter of scale economics
FC   <-  0   # Fix Cost

####################### Start of computation ######################## 

y.factor11 <- c( seq(0.6,1.4, by = 0.2), rep(1.4, 4), seq(1.4,0.6 , by = -0.2), rep(0.6, 8) ) 
y.factor12 <- c( seq(0.6,1.4, by = 0.2), rep(1.4, 4), rep(1.4, 4), rep(1.4,4), seq(1.4,0.6 , by = -0.2)  )  
y.factor21 <- c( rep(0.6, 5), seq(0.7,1.4, by = 0.2),rep(1.4, 4), seq(1.4,0.6 , by = -0.2), rep(0.6,4) )
y.factor22 <- c( rep(0.6, 5), seq(0.7,1.4, by = 0.2), seq(1.4,0.6 , by = -0.2),rep(0.6,8))
y<- cbind(y.factor11,y.factor12,y.factor21,y.factor22)

copula.r1.r2<-mvdc(normalCopula(rho, dim = 2),
                   margins=c("beta", "beta"),
                   paramMargins=list(list(y.factor11[No.], y.factor12[No.]), list(y.factor21[No.], y.factor22[No.])))
r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))

p.1.max <- max(r1.r2[,1])
p.2.max <- max(r1.r2[,2])
p.b.max <- p.1.max + p.2.max 
p.1.min.max <- c(0,p.1.max)
p.2.min.max <- c(0,p.2.max)
p.b.min.max <- c(0,p.b.max)

####################### Start of paraller computation ######################## 

no.cores <- detectCores()
cl<-makeCluster(no.cores)
registerDoParallel(cl)

par(mfrow=c(1,3))
par(mar=c(4,4,3,1)) 
out.p.c <- Max.Profit.PC(r1.r2,p.1.min.max, p.2.min.max,c.1,c.2,alfa,beta,teta,FC)
demand.p.c <- Profit.PC(r1.r2,c(out.p.c$max.profit.p.1, out.p.c$max.profit.p.2), c.1, c.2, alfa, beta, teta, FC)

####################### drawing of PC ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2", main = paste(" PC","\nProfit = ", round(demand.p.c$profit, 0) , "p1 = ",round(demand.p.c$p.1,2),"p2 = ", round(demand.p.c$p.2,2)) )
points(demand.p.c$no.buy, pch = 8, col = "gray80")
points(demand.p.c$buy.1, pch = 17, col = "gray50")
points(demand.p.c$buy.2, pch = 19, col = "gray50")
points(demand.p.c$buy.1.2, pch = 18, col = "gray10")
legend("bottomright", col = c("transparent","gray80","gray50 ", "gray50 ","gray10"), pch=c(1,8,17,19,18), legend=c("", "no buy","buy y1", "buy y2" , "buy y1&y2"), bty="n")
abline(h = demand.p.c$p.2, v = demand.p.c$p.1, lty = 2, lwd = 2 , col = "red")


out.p.b  <- Max.Profit.PB(r1.r2,p.b.min.max,c.1,c.2,alfa,beta,teta,FC) 
demand.p.b <- Profit.PB(r1.r2,out.p.b$max.profit.p.b , c.1, c.2, alfa, beta, teta, FC)
####################### drawing of PB ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2", main = paste(" PB","\nProfit = ", round(demand.p.b$profit, 0) , "p.b = ", round(demand.p.b$p.b,2)) )
points(demand.p.b$no.buy, pch = 8, col = "gray80")
points(demand.p.b$buy.b, pch = 17, col = "gray10")
legend("bottomright", col = c("transparent","gray80","gray10"), pch=c(1,8,17), legend=c("", "no buy", "buy bundle"), bty="n")
abline(a= demand.p.b$p.b[1], b= -1, lty = 2, lwd = 2 , col = "red")


out.m.b <- Max.Profit.MB(r1.r2,p.1.min.max, p.2.min.max, p.b.min.max,c.1,c.2,alfa,beta,teta,FC) 
demand.m.b <- Profit.MB(r1.r2,c(out.m.b$max.profit.p.1, out.m.b$max.profit.p.2, out.m.b$max.profit.p.b), c.1, c.2, alfa, beta, teta, FC)
####################### drawing of MB ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2",main =  paste(" MB ","\nProfit = ", round(demand.m.b$profit, 0) , "p1 = ",round(demand.m.b$p.1,2),"p2 = ", round(demand.m.b$p.2,2), "p.b = ", round(demand.m.b$p.b,2)) )
points(demand.m.b$no.buy , pch = 8, col  = "gray80" ) 
points(demand.m.b$buy.1 , pch = 19,    col  = "gray50") 
points(demand.m.b$buy.2 , pch = 18,    col  = "gray50") 
points(demand.m.b$buy.1.2 , pch = 17,    col  = "gray10") 
legend("bottomright", col = c("transparent","gray80","gray50 ", "gray50 ","gray10"), pch=c(1,8,19,18,17), legend=c("", "no buy","buy y1", "buy y2" , "buy bundle"), bty="n")
abline(a=demand.m.b$p.b, b= -1, lty = 2, lwd = 2 , col = "red")
abline(v = demand.m.b$p.1, h = demand.m.b$p.2, lty = 2, lwd = 2 , col = "red")
####################### END of paraller computation ########################
############################################################################
################# END SECTION 1  ###########################################



################# SECTION 2  #########################################################
################# Frank copula with beta marginal distributions ####################
################# Parameters of visualisation #########################################
################# You can change it ##################################################

N    <-  20000 # Number of observations 
No. <- 14      # Combinations of beta distributions 
tau <- -5      # Parametre of dependency 
teta <-  - 0.3   # Parameter of degree of contingency of valuations (-) substitutes (+) complementary goods
c.1  <-  0   # Parametr of cost of y1 (MC1 for beta = 0, alfa = 0)
c.2  <-  0   # Parametr of cost of y2 (MC2 for beta = 0, alfa = 0)
beta <-  0   # Parametr of scope economics
alfa <-  0   # Parametr of scale economics
FC   <-  0   # Fix Cost

####################### Start of computation ######################## 

y.factor11 <- c( seq(0.6,1.4, by = 0.2), rep(1.4, 4), seq(1.4,0.6 , by = -0.2), rep(0.6, 8) ) 
y.factor12 <- c( seq(0.6,1.4, by = 0.2), rep(1.4, 4), rep(1.4, 4), rep(1.4,4), seq(1.4,0.6 , by = -0.2)  )  
y.factor21 <- c( rep(0.6, 5), seq(0.7,1.4, by = 0.2),rep(1.4, 4), seq(1.4,0.6 , by = -0.2), rep(0.6,4) )
y.factor22 <- c( rep(0.6, 5), seq(0.7,1.4, by = 0.2), seq(1.4,0.6 , by = -0.2),rep(0.6,8))
y<- cbind(y.factor11,y.factor12,y.factor21,y.factor22)

copula.r1.r2<-mvdc(frankCopula(tau, dim = 2),
                   margins=c("beta", "beta"),
                   paramMargins=list(list(y.factor11[No.], y.factor12[No.]), list(y.factor21[No.], y.factor22[No.])))
r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))

p.1.max <- max(r1.r2[,1])
p.2.max <- max(r1.r2[,2])
p.b.max <- p.1.max + p.2.max 
p.1.min.max <- c(0,p.1.max)
p.2.min.max <- c(0,p.2.max)
p.b.min.max <- c(0,p.b.max)

####################### Start of paraller computation ######################## 

no.cores <- detectCores()
cl<-makeCluster(no.cores)
registerDoParallel(cl)

par(mfrow=c(1,3))
par(mar=c(4,4,3,1)) 
out.p.c <- Max.Profit.PC(r1.r2,p.1.min.max, p.2.min.max,c.1,c.2,alfa,beta,teta,FC)
demand.p.c <- Profit.PC(r1.r2,c(out.p.c$max.profit.p.1, out.p.c$max.profit.p.2), c.1, c.2, alfa, beta, teta, FC)

####################### drawing of PC ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2", main = paste(" PC","\nProfit = ", round(demand.p.c$profit, 0) , "p1 = ",round(demand.p.c$p.1,2),"p2 = ", round(demand.p.c$p.2,2)) )
points(demand.p.c$no.buy, pch = 8, col = "gray80")
points(demand.p.c$buy.1, pch = 17, col = "gray50")
points(demand.p.c$buy.2, pch = 19, col = "gray50")
points(demand.p.c$buy.1.2, pch = 18, col = "gray10")
legend("topright", col = c("transparent","gray80","gray50 ", "gray50 ","gray10"), pch=c(1,8,17,19,18), legend=c("", "no buy","buy y1", "buy y2" , "buy y1&y2"), bty="n")
abline(h = demand.p.c$p.2, v = demand.p.c$p.1, lty = 2, lwd = 2 , col = "red")


out.p.b  <- Max.Profit.PB(r1.r2,p.b.min.max,c.1,c.2,alfa,beta,teta,FC) 
demand.p.b <- Profit.PB(r1.r2,out.p.b$max.profit.p.b , c.1, c.2, alfa, beta, teta, FC)
####################### drawing of PB ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2", main = paste(" PB","\nProfit = ", round(demand.p.b$profit, 0) , "p.b = ", round(demand.p.b$p.b,2)) )
points(demand.p.b$no.buy, pch = 8, col = "gray80")
points(demand.p.b$buy.b, pch = 17, col = "gray10")
legend("topright", col = c("transparent","gray80","gray10"), pch=c(1,8,17), legend=c("", "no buy", "buy bundle"), bty="n")
abline(a= demand.p.b$p.b[1], b= -1, lty = 2, lwd = 2 , col = "red")


out.m.b <- Max.Profit.MB(r1.r2,p.1.min.max, p.2.min.max, p.b.min.max,c.1,c.2,alfa,beta,teta,FC) 
demand.m.b <- Profit.MB(r1.r2,c(out.m.b$max.profit.p.1, out.m.b$max.profit.p.2, out.m.b$max.profit.p.b), c.1, c.2, alfa, beta, teta, FC)
####################### drawing of MB ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2",main =  paste(" MB ","\nProfit = ", round(demand.m.b$profit, 0) , "p1 = ",round(demand.m.b$p.1,2),"p2 = ", round(demand.m.b$p.2,2), "p.b = ", round(demand.m.b$p.b,2)) )
points(demand.m.b$no.buy , pch = 8, col  = "gray80" ) 
points(demand.m.b$buy.1 , pch = 19,    col  = "gray50") 
points(demand.m.b$buy.2 , pch = 18,    col  = "gray50") 
points(demand.m.b$buy.1.2 , pch = 17,    col  = "gray10") 
legend("topright", col = c("transparent","gray80","gray50 ", "gray50 ","gray10"), pch=c(1,8,19,18,17), legend=c("", "no buy","buy y1", "buy y2" , "buy bundle"), bty="n")
abline(a=demand.m.b$p.b, b= -1, lty = 2, lwd = 2 , col = "red")
abline(v = demand.m.b$p.1, h = demand.m.b$p.2, lty = 2, lwd = 2 , col = "red")
####################### END of paraller computation ########################
############################################################################
################# END SECTION 1  ###########################################



################# SECTION 3  #########################################################
################# r90Clayton and Clayton copula with beta marginal distributions #####
################# Parameters of visualisation ########################################
################# You can change it ##################################################

N    <-  20000 # Number of observations 
No. <- 14      # Combinations of beta distributions 
tau <- -5      # Parametre of dependency 
teta <-  - 0.3   # Parameter of degree of contingency of valuations (-) substitutes (+) complementary goods
c.1  <-  0   # Parametr of cost of y1 (MC1 for beta = 0, alfa = 0)
c.2  <-  0   # Parametr of cost of y2 (MC2 for beta = 0, alfa = 0)
beta <-  0   # Parametr of scope economics
alfa <-  0   # Parametr of scale economics
FC   <-  0   # Fix Cost

####################### Start of computation ######################## 

y.factor11 <- c( seq(0.6,1.4, by = 0.2), rep(1.4, 4), seq(1.4,0.6 , by = -0.2), rep(0.6, 8) ) 
y.factor12 <- c( seq(0.6,1.4, by = 0.2), rep(1.4, 4), rep(1.4, 4), rep(1.4,4), seq(1.4,0.6 , by = -0.2)  )  
y.factor21 <- c( rep(0.6, 5), seq(0.7,1.4, by = 0.2),rep(1.4, 4), seq(1.4,0.6 , by = -0.2), rep(0.6,4) )
y.factor22 <- c( rep(0.6, 5), seq(0.7,1.4, by = 0.2), seq(1.4,0.6 , by = -0.2),rep(0.6,8))
y<- cbind(y.factor11,y.factor12,y.factor21,y.factor22)

if (tau < 0) {
  copula.r1.r2 <- mvdc(r90ClaytonCopula(tau),
                       margins=c("beta", "beta"),
                       paramMargins=list(list(y.factor11[j], y.factor12[j]), list(y.factor21[j], y.factor22[j])))
  r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))
} else {
  copula.r1.r2 <- mvdc(claytonCopula(tau, dim = 2), 
                       margins=c("beta", "beta"),
                       paramMargins=list(list(y.factor11[j], y.factor12[j]), list(y.factor21[j], y.factor22[j])))
  r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))}

p.1.max <- max(r1.r2[,1])
p.2.max <- max(r1.r2[,2])
p.b.max <- p.1.max + p.2.max 
p.1.min.max <- c(0,p.1.max)
p.2.min.max <- c(0,p.2.max)
p.b.min.max <- c(0,p.b.max)

####################### Start of paraller computation ######################## 

no.cores <- detectCores()
cl<-makeCluster(no.cores)
registerDoParallel(cl)

par(mfrow=c(1,3))
par(mar=c(4,4,3,1)) 
out.p.c <- Max.Profit.PC(r1.r2,p.1.min.max, p.2.min.max,c.1,c.2,alfa,beta,teta,FC)
demand.p.c <- Profit.PC(r1.r2,c(out.p.c$max.profit.p.1, out.p.c$max.profit.p.2), c.1, c.2, alfa, beta, teta, FC)

####################### drawing of PC ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2", main = paste(" PC","\nProfit = ", round(demand.p.c$profit, 0) , "p1 = ",round(demand.p.c$p.1,2),"p2 = ", round(demand.p.c$p.2,2)) )
points(demand.p.c$no.buy, pch = 8, col = "gray80")
points(demand.p.c$buy.1, pch = 17, col = "gray50")
points(demand.p.c$buy.2, pch = 19, col = "gray50")
points(demand.p.c$buy.1.2, pch = 18, col = "gray10")
legend("topright", col = c("transparent","gray80","gray50 ", "gray50 ","gray10"), pch=c(1,8,17,19,18), legend=c("", "no buy","buy y1", "buy y2" , "buy y1&y2"), bty="n")
abline(h = demand.p.c$p.2, v = demand.p.c$p.1, lty = 2, lwd = 2 , col = "red")


out.p.b  <- Max.Profit.PB(r1.r2,p.b.min.max,c.1,c.2,alfa,beta,teta,FC) 
demand.p.b <- Profit.PB(r1.r2,out.p.b$max.profit.p.b , c.1, c.2, alfa, beta, teta, FC)
####################### drawing of PB ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2", main = paste(" PB","\nProfit = ", round(demand.p.b$profit, 0) , "p.b = ", round(demand.p.b$p.b,2)) )
points(demand.p.b$no.buy, pch = 8, col = "gray80")
points(demand.p.b$buy.b, pch = 17, col = "gray10")
legend("topright", col = c("transparent","gray80","gray10"), pch=c(1,8,17), legend=c("", "no buy", "buy bundle"), bty="n")
abline(a= demand.p.b$p.b[1], b= -1, lty = 2, lwd = 2 , col = "red")


out.m.b <- Max.Profit.MB(r1.r2,p.1.min.max, p.2.min.max, p.b.min.max,c.1,c.2,alfa,beta,teta,FC) 
demand.m.b <- Profit.MB(r1.r2,c(out.m.b$max.profit.p.1, out.m.b$max.profit.p.2, out.m.b$max.profit.p.b), c.1, c.2, alfa, beta, teta, FC)
####################### drawing of MB ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2",main =  paste(" MB ","\nProfit = ", round(demand.m.b$profit, 0) , "p1 = ",round(demand.m.b$p.1,2),"p2 = ", round(demand.m.b$p.2,2), "p.b = ", round(demand.m.b$p.b,2)) )
points(demand.m.b$no.buy , pch = 8, col  = "gray80" ) 
points(demand.m.b$buy.1 , pch = 19,    col  = "gray50") 
points(demand.m.b$buy.2 , pch = 18,    col  = "gray50") 
points(demand.m.b$buy.1.2 , pch = 17,    col  = "gray10") 
legend("topright", col = c("transparent","gray80","gray50 ", "gray50 ","gray10"), pch=c(1,8,19,18,17), legend=c("", "no buy","buy y1", "buy y2" , "buy bundle"), bty="n")
abline(a=demand.m.b$p.b, b= -1, lty = 2, lwd = 2 , col = "red")
abline(v = demand.m.b$p.1, h = demand.m.b$p.2, lty = 2, lwd = 2 , col = "red")
####################### END of paraller computation ########################
################# END SECTION 3  ###########################################
############################################################################


################# SECTION 4  #########################################################
################# r90Gumbel and Gumbel copula with beta marginal distributions #####
################# Parameters of visualisation ########################################
################# You can change it ##################################################

N    <-  20000 # Number of observations 
No. <- 14      # Combinations of beta distributions 
tau <- -5      # Parametre of dependency 
teta <-  - 0.3   # Parameter of degree of contingency of valuations (-) substitutes (+) complementary goods
c.1  <-  0   # Parametr of cost of y1 (MC1 for beta = 0, alfa = 0)
c.2  <-  0   # Parametr of cost of y2 (MC2 for beta = 0, alfa = 0)
beta <-  0   # Parametr of scope economics
alfa <-  0   # Parametr of scale economics
FC   <-  0   # Fix Cost

####################### Start of computation ######################## 

y.factor11 <- c( seq(0.6,1.4, by = 0.2), rep(1.4, 4), seq(1.4,0.6 , by = -0.2), rep(0.6, 8) ) 
y.factor12 <- c( seq(0.6,1.4, by = 0.2), rep(1.4, 4), rep(1.4, 4), rep(1.4,4), seq(1.4,0.6 , by = -0.2)  )  
y.factor21 <- c( rep(0.6, 5), seq(0.7,1.4, by = 0.2),rep(1.4, 4), seq(1.4,0.6 , by = -0.2), rep(0.6,4) )
y.factor22 <- c( rep(0.6, 5), seq(0.7,1.4, by = 0.2), seq(1.4,0.6 , by = -0.2),rep(0.6,8))
y<- cbind(y.factor11,y.factor12,y.factor21,y.factor22)

if (tau < 0) {
  copula.r1.r2 <- mvdc(r90GumbelCopula(tau, dim = 2),
                       margins=c("beta", "beta"),
                       paramMargins=list(list(y.factor11[j], y.factor12[j]), list(y.factor21[j], y.factor22[j])))
  r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))
} else {
  copula.r1.r2 <- mvdc(gumbelCopula(tau, dim = 2), 
                       margins=c("beta", "beta"),
                       paramMargins=list(list(y.factor11[j], y.factor12[j]), list(y.factor21[j], y.factor22[j])))
  r1.r2 <- data.frame(rMvdc(N, copula.r1.r2))}

p.1.max <- max(r1.r2[,1])
p.2.max <- max(r1.r2[,2])
p.b.max <- p.1.max + p.2.max 
p.1.min.max <- c(0,p.1.max)
p.2.min.max <- c(0,p.2.max)
p.b.min.max <- c(0,p.b.max)

####################### Start of paraller computation ######################## 

no.cores <- detectCores()
cl<-makeCluster(no.cores)
registerDoParallel(cl)

par(mfrow=c(1,3))
par(mar=c(4,4,3,1)) 
out.p.c <- Max.Profit.PC(r1.r2,p.1.min.max, p.2.min.max,c.1,c.2,alfa,beta,teta,FC)
demand.p.c <- Profit.PC(r1.r2,c(out.p.c$max.profit.p.1, out.p.c$max.profit.p.2), c.1, c.2, alfa, beta, teta, FC)

####################### drawing of PC ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2", main = paste(" PC","\nProfit = ", round(demand.p.c$profit, 0) , "p1 = ",round(demand.p.c$p.1,2),"p2 = ", round(demand.p.c$p.2,2)) )
points(demand.p.c$no.buy, pch = 8, col = "gray80")
points(demand.p.c$buy.1, pch = 17, col = "gray50")
points(demand.p.c$buy.2, pch = 19, col = "gray50")
points(demand.p.c$buy.1.2, pch = 18, col = "gray10")
legend("topright", col = c("transparent","gray80","gray50 ", "gray50 ","gray10"), pch=c(1,8,17,19,18), legend=c("", "no buy","buy y1", "buy y2" , "buy y1&y2"), bty="n")
abline(h = demand.p.c$p.2, v = demand.p.c$p.1, lty = 2, lwd = 2 , col = "red")


out.p.b  <- Max.Profit.PB(r1.r2,p.b.min.max,c.1,c.2,alfa,beta,teta,FC) 
demand.p.b <- Profit.PB(r1.r2,out.p.b$max.profit.p.b , c.1, c.2, alfa, beta, teta, FC)
####################### drawing of PB ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2", main = paste(" PB","\nProfit = ", round(demand.p.b$profit, 0) , "p.b = ", round(demand.p.b$p.b,2)) )
points(demand.p.b$no.buy, pch = 8, col = "gray80")
points(demand.p.b$buy.b, pch = 17, col = "gray10")
legend("topright", col = c("transparent","gray80","gray10"), pch=c(1,8,17), legend=c("", "no buy", "buy bundle"), bty="n")
abline(a= demand.p.b$p.b[1], b= -1, lty = 2, lwd = 2 , col = "red")


out.m.b <- Max.Profit.MB(r1.r2,p.1.min.max, p.2.min.max, p.b.min.max,c.1,c.2,alfa,beta,teta,FC) 
demand.m.b <- Profit.MB(r1.r2,c(out.m.b$max.profit.p.1, out.m.b$max.profit.p.2, out.m.b$max.profit.p.b), c.1, c.2, alfa, beta, teta, FC)
####################### drawing of MB ####################### 
plot(r1.r2, type = "p", col="transparent", xlab="r1", ylab="r2",main =  paste(" MB ","\nProfit = ", round(demand.m.b$profit, 0) , "p1 = ",round(demand.m.b$p.1,2),"p2 = ", round(demand.m.b$p.2,2), "p.b = ", round(demand.m.b$p.b,2)) )
points(demand.m.b$no.buy , pch = 8, col  = "gray80" ) 
points(demand.m.b$buy.1 , pch = 19,    col  = "gray50") 
points(demand.m.b$buy.2 , pch = 18,    col  = "gray50") 
points(demand.m.b$buy.1.2 , pch = 17,    col  = "gray10") 
legend("topright", col = c("transparent","gray80","gray50 ", "gray50 ","gray10"), pch=c(1,8,19,18,17), legend=c("", "no buy","buy y1", "buy y2" , "buy bundle"), bty="n")
abline(a=demand.m.b$p.b, b= -1, lty = 2, lwd = 2 , col = "red")
abline(v = demand.m.b$p.1, h = demand.m.b$p.2, lty = 2, lwd = 2 , col = "red")
####################### END of paraller computation ########################

############################################################################
################# END SECTION 1  ###########################################
############################################################################
```

