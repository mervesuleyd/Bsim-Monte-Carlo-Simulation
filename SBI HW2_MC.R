#!/usr/bin/env Rscript
#' ---
#' title: Bsim Monte Carlo Environment with Viruses + Repeating Seasonality
#' author: Merve, Leo, Felix
#' date: 2025-01-24
#' ---

library(plotrix) ### for draw.ellipse
Bsim = new.env()

##############################################
# 1) Seasonal function: how many new food items
#    to add each iteration (treated as a 'week').
#    - Cycle every 53 weeks
#    - weeks 1..26 => linear from 75 down to 25
#    - weeks 27..53 => linear from 25 up to 75
seasonalFoodCount <- function(iter) {
  # Convert iteration -> cycle in [1..53]
  weekMod = ((iter - 1) %% 53) + 1
  
  if (weekMod <= 26) {
    # linear 75 -> 25 over 26 weeks
    # slope = (25 - 75)/(26 - 1) = -50/25 = -2
    # at weekMod=1 => 75
    # at weekMod=26 => 25
    slope = (25 - 75)/(26 - 1)
    n = 75 + slope*(weekMod - 1)
    return(round(n))
  } else {
    # linear 25 -> 75 over weeks 27..53
    # slope = (75 - 25)/(53 - 27) = 50/26 ~ 1.92
    # at weekMod=27 => 25
    # at weekMod=53 => 75
    slope = (75 - 25)/(53 - 27)
    n = 25 + slope*(weekMod - 27)
    return(round(n))
  }
}

### Initialize data frames: beetles, food, monitor, viruses
Bsim$new <- function (n) {
  self=Bsim
  # create n beetles
  self$beetles = data.frame(
    x = runif(n, min=0, max=50),
    y = runif(n, min=0, max=50),
    points = sample(4:7, n, replace=TRUE),
    color = ifelse(rbinom(n,1,0.2)==1,"orange","red"), 
    # 20% orange, else red
    sex = c("F","M")[ rbinom(n,1,0.5)+1 ],
    age = sample(0:5, n, replace=TRUE),
    energy = rep(10, n),
    ## VIRUS logic: Track infection
    infected     = rep(FALSE, n),
    infectediter = rep(-1,   n)  # -1 means never infected
  )
  # create initial food
  self$food = data.frame(x=NULL, y=NULL, age=NULL)
  self$.food(n*3)
  
  # initialize a viruses df
  num_viruses = 30
  self$viruses = data.frame(
      x   = runif(num_viruses, 0, 50),
      y   = runif(num_viruses, 0, 50),
      age = rep(0, num_viruses)
  )
  
  
  # extended monitor with virus column
  self$monitor=data.frame(
    iter=0,
    beetles=nrow(self$beetles),
    food=nrow(self$food),
    viruses=nrow(self$viruses)
  )
}

Bsim$.food <- function (n=50) {
  self=Bsim
  x=c(rnorm(n*0.4,mean=40,sd=3),
      rnorm(n*0.2,mean=10,sd=3),
      runif(n*0.4,min=0,max=50))
  y=c(rnorm(n*0.4,mean=40,sd=3),
      rnorm(n*0.2,mean=10,sd=3),
      runif(n*0.4,min=0,max=50))
  age=rep(0,n)
  self$food=rbind(self$food,data.frame(x=x,y=y,age=age))
}

Bsim$.drawBeetle <- function (i) {
    self=Bsim
    rad2deg <- function(rad) {(rad * 180) / (pi)}
    deg2rad <- function(deg) {(deg * pi) / (180)}
    draw.beetle = function (x, y, a=0.3, b=0.6, sex='F', 
                            col='red', points=7) {
        draw.ellipse(x, y, a=a, b=b, col=col)
        point_col = ifelse(sex == "F", "purple", "green")
        for (j in 1:points) {
            t = deg2rad((360 / points) * j)
            xp = a * cos(t) * 0.5 + x
            yp = b * sin(t) * 0.6 + y
            points(xp, yp, col=point_col, pch=19, cex=0.7)
        }
    }
    draw.beetle(
        self$beetles[i,'x'],
        self$beetles[i,'y'],
        a=1, b=2,
        sex    = self$beetles[i,'sex'],
        col    = self$beetles[i,'color'],
        points = self$beetles[i,'points']
    )
}
Bsim$drawLandscape <- function () {
  plot(1, type="n", xlim=c(0,50), ylim=c(0,50), asp=1, xlab="", ylab="")
  draw.circle(25,25,3, col="skyblue")
  drawTree <- function (x,y) {
    polygon(
      x=c(-0.5,0.5,0.5,1.5,0,-1.5,-0.5)+x,
      y=c(0,0,1,1,3,1,1)+y,
      col="darkgreen"
    )
  }   
  drawTree(10,10)
  drawTree(12,12)  
  drawTree(14,10)  
  drawTree(38,38)
  drawTree(40,40)  
  drawTree(42,38)  
  drawTree(44,40)  
  drawTree(46,38)  
}

Bsim$drawBeetles <- function () {
    self=Bsim
    self$drawLandscape()
    # draw food
    points(self$food$x, self$food$y, pch=15, col="grey70")
    # optionally draw viruses as small black dots:
    points(self$viruses$x, self$viruses$y, pch=4, col="skyblue", cex=0.7)
    
    # draw beetles with enhanced visualization of points
    for (i in seq_len(nrow(self$beetles))) {
        self$.drawBeetle(i)
    }
    
    idx = nrow(self$monitor)
    title(sprintf(
        "iter: %i | beetles: %i | food: %i | viruses: %i",
        self$monitor$iter[idx],
        self$monitor$beetles[idx],
        self$monitor$food[idx],
        self$monitor$viruses[idx]
    ))
}

##
## Main iteration routine
##
Bsim$iter <- function (sd=1, sight=2, debug=TRUE,
                       infection.distance=1,
                       infection.prob=0.10,
                       virus.death.prob=0.05,
                       infected.beetle.death.prob=0.10) {
  self=Bsim
  
  #### 1) Move beetles randomly
  x=rnorm(nrow(self$beetles),mean=0,sd=sd)
  y=rnorm(nrow(self$beetles),mean=0,sd=sd)
  self$beetles$x = pmin(pmax(self$beetles$x + x, 0), 50)
  self$beetles$y = pmin(pmax(self$beetles$y + y, 0), 50)
  
  #### 2) Look for food
  if(nrow(self$food)>0 && nrow(self$beetles)>0) {
    D = as.matrix(dist(rbind(self$beetles[,c("x","y")],
                             self$food[,c("x","y")])))
    n = nrow(self$beetles)
    nfood = nrow(self$food)
    # distance rows 1..n => beetles, columns (n+1)..(n+nfood) => food
    for (i in seq_len(n)) {
      f = D[i, (n+1):(n + nfood)]
      if (any(f < sight)) {
        idxMin = which(f < sight)
        if (length(idxMin)>0) {
          # pick one randomly
          idxPick = sample(idxMin,1)
          # remove that food, increase energy
          self$beetles$energy[i] = self$beetles$energy[i] + 2
          # set D => large so no one else eats it
          D[,n+idxPick] = 999
        }
      }
    }
    # remove eaten food
    eatenMask = apply(D[ , (n+1):(n+nfood)], 2, function(col) any(col==999))
    self$food = self$food[ ! eatenMask, ]
  }
  
  #### 3) Age & Energy update for beetles
  self$beetles$age    = self$beetles$age + 1
  self$beetles$energy = self$beetles$energy - 1
  
  # remove beetles that starve
  starved = which(self$beetles$energy<0)
  if (length(starved)>0) {
    if(debug) cat(length(starved),"beetle(s) starved...\n")
    self$beetles = self$beetles[-starved,]
  }
  
  #### 4) Lake kills
  # any beetle in radius <3 from (25,25) dies
  if(nrow(self$beetles)>0) {
    DLake = sqrt( (self$beetles$x-25)^2 + (self$beetles$y-25)^2 )
    inLake = which(DLake < 3)
    if (length(inLake)>0) {
      if(debug) cat(length(inLake),"beetle(s) in lake...\n")
      self$beetles = self$beetles[-inLake, ]
    }
  }
  
  self$food$age = self$food$age + 1
  olderThan10 = which(self$food$age > 10)
  if (length(olderThan10) > 0) {
      removeIdx = olderThan10[rbinom(length(olderThan10), 1, 0.1) == 1]
      if (length(removeIdx) > 0) {
          if (debug) cat("Removing", length(removeIdx), "old food...\n")
          self$food = self$food[-removeIdx, ]
      }
  }
  
  # Calculate the current iteration number
  currentIter = self$monitor$iter[nrow(self$monitor)] + 1
  
  # Determine how much food to add based on the seasonal function
  nFoodToAdd = seasonalFoodCount(currentIter)
  
  # Distribute food across specific regions
  nCluster1 = floor(nFoodToAdd * 0.4)
  nCluster2 = floor(nFoodToAdd * 0.4)
  nUniform = nFoodToAdd - nCluster1 - nCluster2  # Ensure total equals nFoodToAdd
  
  newfood = data.frame(
      x = c(rnorm(nCluster1, mean = 12, sd = 5),  # Cluster near (12, 12)
            rnorm(nCluster2, mean = 42, sd = 5),  # Cluster near (42, 42)
            runif(nUniform, 0, 50)),              # Uniform across grid
      y = c(rnorm(nCluster1, mean = 12, sd = 5),  # Match distribution of x
            rnorm(nCluster2, mean = 42, sd = 5),
            runif(nUniform, 0, 50)),
      age = rep(0, nFoodToAdd)  # Ensure consistent length
  )
  
  if (!all(colnames(newfood) == colnames(self$food))) {
      stop("Column mismatch between `newfood` and `self$food`")
  }
  
  # Add new food to the existing food data frame
  self$food = rbind(self$food, newfood)
  
  # Remove food items outside the grid (0, 50)
  outOfBounds = which(self$food$x < 0 | self$food$x > 50 | self$food$y < 0 | self$food$y > 50)
  if (length(outOfBounds) > 0) {
      self$food = self$food[-outOfBounds, ]
  }
  
  # Cap the total number of food items to 1000
  if (nrow(self$food) > 1000) {
      keep = sample(seq_len(nrow(self$food)), 1000)
      self$food = self$food[keep, ]
  }
  
  
  #### 6) VIRUS logic
  # Infect beetles with probability 10% if distance < 1
  if(nrow(self$viruses)>0 && nrow(self$beetles)>0) {
    DV = as.matrix(dist(
      rbind(self$viruses[,c("x","y")],
            self$beetles[,c("x","y")])
    ))
    nv = nrow(self$viruses)
    nb = nrow(self$beetles)
    # rows 1..nv => viruses, columns nv+1..(nv+nb) => beetles
    for (v in seq_len(nv)) {
      dVB = DV[v,(nv+1):(nv+nb)]
      closeBeetles = which(dVB < infection.distance)
      if (length(closeBeetles)>0) {
        # Each close beetle can get infected w/ p=infection.prob
        for (cb in closeBeetles) {
          bidx = cb
          if (! self$beetles$infected[bidx]) {
            # Also check immunity
            wasInfectedBefore = (self$beetles$infectediter[bidx]>=0)
            currentIter = self$monitor$iter[nrow(self$monitor)]
            infectedAt  = self$beetles$infectediter[bidx]
            if(wasInfectedBefore) {
              # how long ago was it infected?
              if((currentIter - infectedAt) < 5) {
                # still infected or within immune wait
              } else {
                # immune, skip
                next
              }
            } else {
              # brand new infection possible
              if(runif(1)< infection.prob) {
                self$beetles$infected[bidx]     = TRUE
                self$beetles$infectediter[bidx] = currentIter
              }
            }
          }
        }
      }
    }
  }
  
  # For each infected beetle that is still <5 iters infected => spawn viruses + chance of death
  if(nrow(self$beetles)>0) {
    currentIterPlusOne = self$monitor$iter[nrow(self$monitor)] + 1
    infectedMask = which(self$beetles$infected == TRUE)
    if(length(infectedMask)>0) {
      for(bi in infectedMask) {
        if( (currentIterPlusOne - self$beetles$infectediter[bi]) < 5 ) {
          # produce 2 new viruses near this beetle
          newX = rnorm(2, mean=self$beetles$x[bi], sd=1)
          newY = rnorm(2, mean=self$beetles$y[bi], sd=1)
          newV = data.frame(x=newX,y=newY,age=rep(0,2))
          self$viruses = rbind(self$viruses, newV)
          
          # chance that infected beetle dies
          if(runif(1) < infected.beetle.death.prob) {
            if(debug) cat("An infected beetle died from virus.\n")
            self$beetles$energy[bi] = -99 # mark for removal
          }
        } else {
          # 5 or more iterations => consider it immune
          # do nothing
        }
      }
      # remove any beetles with energy <0
      dead = which(self$beetles$energy<0)
      if(length(dead)>0) {
        self$beetles = self$beetles[-dead,]
      }
    }
  }
  
  # Age viruses & random removal
  if(nrow(self$viruses)>0) {
    self$viruses$age = self$viruses$age + 1
    removeV = which(rbinom(nrow(self$viruses),1,virus.death.prob)==1)
    if(length(removeV)>0) {
      self$viruses = self$viruses[-removeV,]
    }
    # also remove out-of-bounds viruses
    outv = which(self$viruses$x<0 | self$viruses$x>50 | 
                   self$viruses$y<0 | self$viruses$y>50)
    if(length(outv)>0) {
      self$viruses = self$viruses[-outv,]
    }
  }
  
  #### 7) Mating
  self$mating()
  
  #### 8) Update monitor
  idx = nrow(self$monitor)
  newMonitorRow = data.frame(
      iter = currentIter,
      beetles = nrow(self$beetles),
      food = nrow(self$food),
      viruses = nrow(self$viruses),
      males = sum(self$beetles$sex == "M"),
      females = sum(self$beetles$sex == "F")
  )
  
  # Ensure `newMonitorRow` matches `self$monitor` structure
  missingCols = setdiff(colnames(self$monitor), colnames(newMonitorRow))
  if (length(missingCols) > 0) {
      for (col in missingCols) {
          newMonitorRow[[col]] = NA  # Add missing columns with NA values
      }
  }
  
  # Align column order
  newMonitorRow = newMonitorRow[, colnames(self$monitor)]
  
  self$monitor = rbind(self$monitor, newMonitorRow)
}

Bsim$mating <- function (sight=4, min.female=10, min.male=5,
                         min.age=10, childs=5, debug=TRUE) {
  self=Bsim
  candidate.female = which(
    self$beetles$age>min.age &
      self$beetles$sex=="F"    &
      self$beetles$energy>min.female
  )
  childs.df=NULL
  if (length(candidate.female)>0) {
    D=as.matrix(dist(self$beetles[,c("x","y")]))
    for (f in candidate.female) {
      neighbors = which(D[f,]<sight)
      if(length(neighbors)>1) {
        for (b in neighbors) {
          if (b==f) next
          if (self$beetles$sex[b]=="M" &&
              self$beetles$energy[b]>min.male &&
              self$beetles$age[b]>min.age) {
            if (debug) {
              cat(sprintf("Female %i mates with male %i\n",f,b))
            }
            x=runif(childs,
                    min=min(self$beetles[c(f,b),'x']),
                    max=max(self$beetles[c(f,b),'x']))
            y=runif(childs,
                    min=min(self$beetles[c(f,b),'y']),
                    max=max(self$beetles[c(f,b),'y']))
            sx=sample(c("F","M"), childs, replace=TRUE)
            cc=sample(self$beetles$color[c(f,b)], childs, replace=TRUE)
            pp=sample(self$beetles$points[c(f,b)], childs, replace=TRUE)
            newBorn = data.frame(
              x=x, y=y, sex=sx, color=cc, points=pp,
              age=0, energy=1,
              infected=FALSE, infectediter=-1
            )
            if (is.null(childs.df)) {
              childs.df = newBorn
            } else {
              childs.df = rbind(childs.df,newBorn)
            }
            self$beetles$energy[f] = self$beetles$energy[f] - (childs-1)
            self$beetles$energy[b] = self$beetles$energy[b] - 1
            break
          }
        }
      }
    }
  }
  if(!is.null(childs.df)) {
    self$beetles = rbind(self$beetles, childs.df)
    # shuffle them to avoid ordering bias
    self$beetles = self$beetles[sample(seq_len(nrow(self$beetles))), ]
  }
}

Bsim$plotMonitor <- function () {
    self=Bsim
    # to avoid y-scale issues, pick max across all
    ymax = max(c(self$monitor$food, self$monitor$beetles, self$monitor$viruses, self$monitor$males, self$monitor$females))
    plot(self$monitor$iter, self$monitor$food, col="grey60", type="l",
         ylim=c(0, ymax), ylab="Counts", xlab="Iterations",
         main="Model Monitoring", lwd=3)
    grid()
    lines(self$monitor$iter, self$monitor$beetles, col="blue", lwd=3)
    lines(self$monitor$iter, self$monitor$viruses, col="skyblue", lwd=3)
    legend("topright", lwd=3, col=c("grey60", "blue", "skyblue"),
           legend=c("Food", "Total Beetles", "Viruses"),
           lty=c(1, 1, 1))
}

usage <- function (argv) {
  cat(sprintf("Usage: %s N\n  Where N is the number of iterations.\n",argv[1]))
}

main <- function (argv) {
  if (length(argv) == 1) {
    usage(argv)
  } else if (!grepl("^[0-9]+$",argv[2])) {
    cat("Error: Second argument must be a number!\n")
    usage(argv)
  } else {
    t1=as.POSIXct(Sys.time())
    Bsim$new(30)
    pdf("bsim_virus.pdf")
    for (i in 1:as.integer(argv[2])) {
      Bsim$iter()
      Bsim$drawBeetles()
    }
    Bsim$plotMonitor()
    dev.off()
    t2=as.POSIXct(Sys.time())
    cat(sprintf("Success! bsim_virus.pdf generated in %3.2f seconds.\n",
                difftime(t2,t1,units="sec")))
  }

}

if (sys.nframe() == 0L && !interactive()) {
  binname=gsub("--file=","",grep("--file",commandArgs(),value=TRUE)[1])
  main(c(binname,commandArgs(trailingOnly=TRUE)))
}
