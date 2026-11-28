### Now we have a billion .csv files with individual AIC results, let's make R turn them into an AIC table :) 
library(secr)
filelist = list.files('./Individual_Model_Outputs', pattern="*.csv$", full.names = T)
df_input_list <- lapply(filelist, read.csv)
df_merged <- do.call(rbind, df_input_list)
df_merged <- df_merged[,-1] #accidental junk column
head(df_merged[order(df_merged$AICc, decreasing = F), ])


#current top mod is D~opnearl_wg84 + site g0~h2 sigma~h2 pmix~h2
#but session is also almost identical, so we'll add that in for yearly estimates
topmod <- readRDS("./Individual_Model_Outputs/D_opnearl_wg84 + session + site.rdsg0_h2.rdssigma_h2.rds") #my attempt to auto name these added extra .rds oops haha 
region_mask <- readRDS("./Model_Run/region_mask.rds") #grab the mask

#### For SC-wide density estimates:
## my computer does NOT appreciate this next line:
derv <- derived(topmod, se.esa = FALSE)
#esa doesn't show SE estimates b/c se.esa is set to FALSE to save time. We don't need it though.
#2019: 9.512961/100km^2
#2020: 8.621014/100km^2
#this is already a density for the area surveyed each year, don't need to worry about adjusting for area. 


##For g0/sigma/pmix derived results:
predict(topmod) 
#these are already correctly transformed
## don't use this method for the D estimates though, since those rely on spatial covariates 

### Only other thing we need is site densities/abundance for each year 
## region.N isn't working for me and that would be the preferable way to do this. So I grabbed the source code from Github, tracked down the error, and re-named the function:
source('region_N_fixed.R')

# unfortunately we have to do this one site at a time 
## But we can automate that process too

mysites <- unique(covariates(region_mask[2][1]$`2020`)$site)
mysessions <- c('2019', '2020')

results <- list()
for(i in 1:length(mysites)){ #each site
  if(i != 2 & i !=9){#Acebasin and Libhill say no to 2019 (b/c not surveyed)
    site_mask_2019 <- subset(region_mask[1][1]$`2019`, covariates(region_mask[1][1]$`2019`)$site == mysites[i])
    object <- topmod
    session <- '2019'
    region <- site_mask_2019
    regionmask <- site_mask_2019
    rm(seEN); rm(indx); rm(myinds); rm(betaD); rm(D_se); #ignore these warnings
    est_2019 <- region.N.secr_fixed(topmod, region = site_mask_2019, session = '2019')
  }
  site_mask_2020 <- subset(region_mask[2][1]$`2020`, covariates(region_mask[2][1]$`2020`)$site == mysites[i])
  object <- topmod
  session <- '2020'
  region <- site_mask_2020
  regionmask <- site_mask_2020
  rm(seEN); rm(indx); rm(myinds); rm(betaD); rm(D_se);
  est_2020 <- region.N.secr_fixed(topmod, region = site_mask_2020, session = '2020')
  
  if(i == 2 | i == 9){est_2019 <- data.frame(E.N = "not estimated")}
    results[[i]] <- list(est_2019, est_2020)
    names(results[[i]]) <- paste0(mysites[i], c("2019", "2020"))
}
names(results) <- mysites
results
