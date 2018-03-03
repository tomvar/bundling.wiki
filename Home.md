

## Goal 
The goal of the package is to find the optimal pricing scheme for bundling.

Step 1 

The simulation of the reservation prices  
The crucial stage of the simulation is to obtain the sample of the reservation prices from a two-dimensional distribution which can model a wide range of the possible price behaviors. For this purpose, we utilize the random samples from the various copula functions families with the different marginal distributions. The formal definition of the copula function is included in the article as the equation (5) and can be found in Nelsen (2013). Here we present a set of visualization for the first simulation in which:
* we used the Gaussians (Normal), Frank, Clayton, and Gumbel copulas to model the different types of the dependencies and the different degrees of the dependency measures 
* we used the combinations of the marginal beta distributions to model the different prices behavior 
The presented visualizations give a good intuition about i) the properties of the copula functions, ii)  the behavior of the prices generated in the research.  Based on the presented R-CRAN codes one can repeat and extend these simulations.

Why copulas?
For simplicity, one can treat a copula as a joint distribution of the random variables. But by using a copula function one can define independently: 
* the various types of the dependencies between the variables 
* the type of each marginal distribution and their parameters
This feature is very useful and cannot be found in a typical multivariate distribution. For example: in the Gaussian (Normal) copula the dependency between the variables are defined with a matrix of Pearson correlation coefficients. The copula extracts the dependency structure and “glues” (couple) it with any marginal distributions. If one couple the normal marginal distributions, one obtains the properties of the standard multivariate normal distribution. But using the different types of margins, one obtains the joint distribution, which cannot be described by the standard multivariate distribution. 
To show the difference in copulas with regard to the marginal distributions, use R code sections 0 and 1 (Code 1). One can compare: i) the normal copulas with the normal margins (multivariate normal distribution), ii) the normal copula and the uniform margins. In the simulation, one can change the correlation parameter ρ and the parameters of the marginal distributions. [Copy it to open the script in R-studio and then run a section by section.]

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
