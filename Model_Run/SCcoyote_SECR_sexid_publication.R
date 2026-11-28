### Version for cluster ####

#This command relate to running a BASH script to run many scenarios at once via a cluster computer
eval(parse(text=paste(commandArgs(trailingOnly = TRUE), collapse=";")))

### Load Libraries
library(sp)
library(secr)
library(raster)


#################################################################################################################################

# load('SCcoyote_SECR_sexid_finaldata_pubenviro.RData') #grab data
#my_mask <- readRDS('region_mask.rds')
# ### I ran this first, so it would be available for all future models ######
# # Let's run a null model that will be used in the rest of the models under the "starting" function secr
#null1920.hcov <- secr.fit(capthist = ch1920sexid,
#                          mask = my_mask,
#                          model = list(D~site, g0 ~ 1, sigma ~ 1),
#                          method = 'Nelder-Mead',
#                          hcov = "SexID",
#                          trace = TRUE, ncores = 3
#                          )
# saveRDS(null1920.hcov, "null1920.hcov.12_2023.rds")

#################################################################################################################################
load('SCcoyote_SECR_sexid_finaldata_pubenviro.RData') #grab data
null1920.hcov.12_2023 <- readRDS('null1920.hcov.12_2023.rds') #grab data
my_mask <- readRDS('region_mask.rds') #updated mask with regions

### The literature suggests you can't really run D/g0/sigma separately for model selection, so I'm going to try to run all of them together. We'll see if the cluster explodes :)
#this is me listing all the models:
Dopts <- c("D ~ site", "D ~ session + site", "D ~ ag_wg84 + forest_wg84 + opnearl_wg84 + site", 
           "D ~ ag_wg84 + forest_wg84 + opnearl_wg84 + session + site", 
           "D ~ ag_wg84 + site", "D ~ forest_wg84 + site", "D ~ opnearl_wg84 + site","D ~ ag_wg84 + session + site", 
           "D ~ forest_wg84 + session + site", "D ~ opnearl_wg84 + session + site") 

g0opts <- c("g0 ~ h2", "g0 ~ 1")
sigma <- c("sigma ~ h2", "sigma ~ 1")
mymod <- list()
  for(a in 1:length(g0opts)){
    for(b in 1:length(sigma)){
      for(i in 1:length(Dopts)){
      mymod <- c(mymod, list(as.formula(Dopts[i]), as.formula(g0opts[a]),as.formula(sigma[b])))
    }
  }
  }

## "Start" is a value provided by the bash script
## if Start is 1, we want the first model, which has D, g0 and sigma so it will be mymod[c(1,2,3)]
# if Start is 2, we want the second model, which is mymod[c(4,5,6)]
# so the formula is 3*(Start-1)+1
# Run our detection models using session and sexID as covariates for g0 and sigma
candidate.hcov <- secr.fit(capthist = ch1920sexid, 
                              model = mymod[(3*(Start-1)+1):(3*(Start-1)+1 + 2)],
                              mask = my_mask, 
                              method = 'Nelder-Mead', 
                              control=list(maxit=10000),
                              hcov = "SexID", 
                              start = null1920.hcov.12_2023, 
                              trace = TRUE, ncores = 3
                              )
modname <- paste0(as.character(mymod[(3*(Start-1)+1):(3*(Start-1)+1 + 2)]), ".rds", sep = "", collapse = '')
#when we save this, our system won't appreciate the '~' signs in the name, so we gotta adjust a little
modname <- gsub(' ~ ', '_', modname)
saveRDS(candidate.hcov, modname)

aicname <- paste0(as.character(mymod[(3*(Start-1)+1):(3*(Start-1)+1 + 2)]), "AIC.csv", sep = "", collapse = '')
aicname <- gsub(' ~ ', '_', aicname)
write.csv(AIC(candidate.hcov), aicname)
print(AIC(candidate.hcov)) #just so I have something to look at when I'm checking on these models

### This script can then be run with each candidate model running at the same time on the cluster. We can probably do a mix of 30-ish at the same time. Then we can write another fun script to collect all the AIC files easily so we don't have to do it by hand (eww) for 144 models.

