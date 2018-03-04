# Goal 
The goal of the package is to find the optimal pricing scheme for bundling.

##Step 1 The simulation of the reservation prices  

The crucial stage of the simulation is to obtain the sample of the reservation prices from a two-dimensional distribution which can model a wide range of the possible price behaviors. For this purpose, we utilize the random samples from the various copula functions families with the different marginal distributions. The formal definition of the copula function  can be found in Nelsen (2013). Here we present a set of visualization for the first simulation in which:
* we used the Gaussians (Normal), Frank, Clayton, and Gumbel copulas to model the different types of the dependencies and the different degrees of the dependency measures 
* we used the combinations of the marginal beta distributions to model the different prices behavior 
The presented visualizations give a good intuition about i) the properties of the copula functions, ii)  the behavior of the prices generated in the research.  Based on the presented R-CRAN codes one can repeat and extend these simulations.

###Why copulas?
For simplicity, one can treat a copula as a joint distribution of the random variables. But by using a copula function one can define independently: 
* the various types of the dependencies between the variables 
* the type of each marginal distribution and their parameters
This feature is very useful and cannot be found in a typical multivariate distribution. For example: in the Gaussian (Normal) copula the dependency between the variables are defined with a matrix of Pearson correlation coefficients. The copula extracts the dependency structure and “glues” (couple) it with any marginal distributions. If one couple the normal marginal distributions, one obtains the properties of the standard multivariate normal distribution. But using the different types of margins, one obtains the joint distribution, which cannot be described by the standard multivariate distribution. 
To show the difference in copulas with regard to the marginal distributions, use R code sections 0 and 1 (Code 1). One can compare: i) the normal copulas with the normal margins (multivariate normal distribution), ii) the normal copula and the uniform margins. In the simulation, one can change the correlation parameter ρ and the parameters of the marginal distributions. [Copy it to open the script in R-studio and then run a section by section.]

![wiki1 ](https://github.com/tomvar/bundling/blob/master/wiki/3.png)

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
Three Archimedean copulas: the Frank, Clayton and Gumbel copulas differ then the Gaussians copulas in the representation of the dependency of the reservation prices r1, r2. The dependency between the marginal distributions is measured by one parameter. Three Archimedean copulas use different than linear Pearson correlation dependency measures. The Gumbel, Clayton and Frank copulas exhibit the significant differences in their proprieties. Thus their direct comparison is difficult. 
The Clayton copula has an asymmetric degree of the dependence τ between the variables, i.e., an increase of the prices is accompanied by an increase in the relationship between the valuations. It is more likely that people with the high valuation of y1 will also highly value y2. On the other hand, a decrease in the valuations lowers the dependence between them. This means that the high-value customers are more homogeneous than the customers with the low valuations. The Gumbel copula also introduces an asymmetric dependence between the variables, but of the reverse relation to the Clayton copula. The customers with the lower prices are more homogeneous in their valuations than the customers with, the higher valuations. The Frank copula may be a benchmark to compare these two types of copulas because both negative and positive dependences are symmetric. The Gumbel copula models only a positive dependence, while the Frank and Clayton copulas model them both. Clayton copula for the parameter τ=-1 shows a perfect negative dependence similar to the Gaussian copula for ρ=-1. For τ∈[-1,0) the distribution of prices remains unintuitive. For the reservation prices (r1, r2) close to 0, there are no observations, and there exists a convex function, which cuts off the areas with and without observations. 

![w2](https://github.com/tomvar/bundling/blob/master/wiki/4.png)

![w3](https://github.com/tomvar/bundling/blob/master/wiki/5.png)

To obtain the interpretable and negative dependence for the Clayton and Gumbel copulas, we use the rotated 900 versions of them. 

![w6](https://github.com/tomvar/bundling/blob/master/wiki/6.png)

Finally, the prices r1 and r2 were generated with the copulas with the varying dependency parameters: i) Gaussian ρ∈[-1,1] ii) Frank τ∈[-10,10]\\{∅} , iii) rotated Gumbel τ∈[-6, 1] and Gumbel τ∈[1,6] iv) rotated Clayton τ ∈[-6,0] and Clayton τ ∈(0,6].

###Why beta distributions?
With two marginal beta distributions of the different degrees of the dependency, one can model the all possible variants of the consumer segmentation for a two product case. The beta distribution is very flexible. The combination of the parameters α and β give all possible behaviors of the prices.  The graph below shows the all used distributions.




