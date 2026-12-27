# =============================================================================
# Correlation and Selection Stability in High-Dimensional Penalized Regression
# Francis Okyere | Reproducible manuscript analysis | R >= 4.2 recommended
# Run in RStudio: source("HD_Full_Study_Analysis.R")
# Production full study. No pilot settings are inherited from the R session.
# Optional HD_FULL_STAGES and HD_FULL_REAL_DATASETS permit staged resumption.
# All numerical results are produced from code, not hard-coded.
# =============================================================================

# ---- 0. Configuration --------------------------------------------------------
# Paper2 working directory on Francis's Windows computer.
# Forward slashes are intentional: R accepts them on Windows.
# For another computer, set HD_PROJECT_DIR to an existing project folder.
PROJECT_DIR <- Sys.getenv(
  "HD_PROJECT_DIR",
  unset = "C:/Users/kokye/OneDrive/Desktop/FSU_Dept Statistics/Spring 2027/Paper2"
)

# Install glmnet and quadprog once, outside this script, if missing.

if (!dir.exists(PROJECT_DIR)) {
  stop("Project directory does not exist: ", PROJECT_DIR,
       "\nCreate that folder or set HD_PROJECT_DIR to your actual project directory.")
}
setwd(PROJECT_DIR)
message("Paper2 working directory: ", getwd())

# Production-only configuration; ignore old HD_MODE/HD_STAGES/HD_OUTPUT
# variables from pilot runs. Keep a single fixed full-study output directory.
MODE <- "full"
FULL <- TRUE
STAGES <- unique(trimws(strsplit(Sys.getenv("HD_FULL_STAGES","theory,simulation,real"),",")[[1]]))
OUT <- "HD_results_final_full"
ROOT <- OUT
if (!length(STAGES) || any(!STAGES %in% c("theory","simulation","real")))
  stop("HD_FULL_STAGES must contain theory, simulation, and/or real.")
requested_datasets <- unique(trimws(strsplit(Sys.getenv("HD_FULL_REAL_DATASETS","Corn,Riboflavin"),",")[[1]]))
if("real" %in% STAGES && (!length(requested_datasets) ||
   any(!requested_datasets %in% c("Corn","Riboflavin"))))
  stop("HD_FULL_REAL_DATASETS must be Corn, Riboflavin, or Corn,Riboflavin.")
CFG <- list(seed=20261224L, theory_B=10000L,
            sim_R=100L, test_n=1000L,
            real_R=10L, outer_K=5L,
            stability_B=50L,
            inner_K=5L,
            fractions=exp(seq(log(1),log(.005),length.out=35L)),
            alphas=c(.1,.3,.5,.7,.9),
            ridge=.1, adaptive_gamma=1, weight_epsilon=.05,
            zero_tol=1e-7, snr=3, subsample_fraction=.8,
            solver_version="final-v1-certified",
            kkt_abs=5e-5,kkt_relative=5e-4,dual_gap_tol=1e-4)
METHODS <- c("Lasso","Adaptive Lasso","Elastic Net","Adaptive Elastic Net")
RULES <- c("CV-min","Sparse-1SE")
COLS <- setNames(c("#2563A8","#C65D20","#168578","#8047A1"),METHODS)
# Detect a pilot configuration if someone manually renamed a pilot directory.
old_config <- file.path(OUT,"metadata","configuration.txt")
if(file.exists(old_config)) {
  old_lines <- trimws(readLines(old_config,warn=FALSE))
  i <- match("$sim_R",old_lines)
  if(!is.na(i) && length(old_lines)>i && old_lines[i+1L]=="[1] 2")
    stop("The output directory contains pilot results. Move it to a safe name; do not overwrite it.")
}
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
for (d in c("tables","figures","raw","checkpoints","metadata"))
  dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
write_out <- function(x,name,dir="tables")
  write.csv(x,file.path(OUT,dir,paste0(name,".csv")),row.names=FALSE,na="")
atomic_save <- function(obj,path) {
  tmp <- tempfile(pattern="checkpoint_",tmpdir=dirname(path))
  saveRDS(obj,tmp)
  if (!file.rename(tmp,path)) {unlink(tmp);stop("Cannot save checkpoint: ",path)}
}
checkpoint <- function(path,key,fun) {
  if (file.exists(path)) {
    z <- readRDS(path)
    if (!identical(z$key,key)) stop("Checkpoint configuration changed: ",path,
       ". Use a new HD_OUTPUT directory or remove outdated checkpoints.")
    return(z$value)
  }
  value <- fun()
  atomic_save(list(key=key,value=value),path)
  value
}
seed_for <- function(stage, i=0L, j=0L) {
  as.integer((as.double(CFG$seed)+stage*1000000+i*10007+j*101) %% 2147483646 + 1)
}
require_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop("Install required R packages first: install.packages(c(",
                           paste(sprintf('"%s"',missing),collapse=", "),"))")
}
if (any(c("simulation","real") %in% STAGES)) require_packages(c("glmnet","quadprog"))
capture.output(CFG,file=file.path(OUT,"metadata","configuration.txt"))
capture.output(sessionInfo(),file=file.path(OUT,"metadata","session_info.txt"))
message("Mode: ",MODE," | Output: ",normalizePath(OUT)," | Stages: ",paste(STAGES,collapse=", "))

# Stage-level production status. A stopped run leaves its last checkpoint
# intact; only mark completion after the stage's structural checks pass.
stage_status_path <- file.path(ROOT,"metadata","full_study_status.csv")
record_stage <- function(stage,status,detail="") {
  old <- if(file.exists(stage_status_path))
    read.csv(stage_status_path,stringsAsFactors=FALSE) else
    data.frame(stage=character(),status=character(),updated=character(),detail=character())
  old <- old[old$stage!=stage,,drop=FALSE]
  row <- data.frame(stage=stage,status=status,updated=format(Sys.time()),detail=detail)
  write.csv(rbind(old,row),stage_status_path,row.names=FALSE,na="")
}
run_stage <- function(stage,expr) {
  started <- Sys.time()
  record_stage(stage,"running")
  tryCatch({
    force(expr)
    status <- if(stage=="real" &&
      !all(file.exists(file.path(ROOT,c("Corn","Riboflavin"),"metadata","COMPLETE.txt"))))
      "partial" else "complete"
    elapsed <- round(as.numeric(difftime(Sys.time(),started,units="mins")),2)
    record_stage(stage,status,paste("Elapsed minutes:",elapsed))
    message("===== STAGE ",stage,": ",toupper(status)," | ",elapsed," minutes =====")
  },error=function(e) {
    record_stage(stage,"failed",conditionMessage(e))
    stop(e)
  })
}
# Save every figure as PDF (vector) and PNG (300 dpi).
draw_figure <- function(name,fun,width=7,height=5) {
  for (ext in c("pdf","png")) {
    path <- file.path(OUT,"figures",paste0(name,".",ext))
    if(ext=="pdf") pdf(path,width=width,height=height,useDingbats=FALSE)
    else png(path,width=width,height=height,units="in",res=300)
    tryCatch(fun(),finally=dev.off())
  }
}

# ---- 1. Exact theory and two-active-predictor Monte Carlo -------------------
# Objective: RSS/(2*n) + l1*sum(abs(beta)) + l2*sum(beta^2)/2.
# X'X/n has diagonal 1, off-diagonal rho; true beta=(theta/2,theta/2).
# M=(Z1+Z2)/2, D=(Z1-Z2)/2, Z=X'Y/n.
score_parameters <- function(n, rho, theta, sigma, l1, l2) {
  stopifnot(n > 2, rho >= 0, rho < 1, sigma > 0, theta > 0,
            l1 >= 0, l2 >= 0)
  a <- 1 + rho + l2; b <- 1 - rho + l2
  list(a = a, b = b, k = b/a, mu = theta*(1+rho)/2,
       sm = sigma*sqrt((1+rho)/(2*n)),
       sd = sigma*sqrt((1-rho)/(2*n)),
       kappa = sqrt(2*n)*b/(a*sqrt(1-rho)))
}

# Exact probability of both positive or both nonzero, including all signs.
# Integrate over standard normal M; split at M = -l1, 0, l1.
exact_prob <- function(n, rho, theta, sigma, l1, l2) {
  q <- score_parameters(n,rho,theta,sigma,l1,l2)
  integrate_piece <- function(f, lo, hi) {
    # +/-12 standard deviations truncates at negligible Gaussian tail mass.
    lo <- max(-12, lo); hi <- min(12, hi)
    if (lo >= hi) return(0)
    integrate(f, lo, hi, subdivisions=300L, rel.tol=1e-8,
              abs.tol=1e-10)$value
  }
  pp <- function(t) {
    m <- q$mu + q$sm*t
    (2*pnorm(q$k*pmax(m-l1,0)/q$sd)-1)*dnorm(t)
  }
  nn <- function(t) {
    m <- q$mu + q$sm*t
    (2*pnorm(q$k*pmax(-m-l1,0)/q$sd)-1)*dnorm(t)
  }
  op <- function(t) {
    m <- q$mu + q$sm*t
    2*pnorm((l1+q$k*abs(m))/q$sd, lower.tail=FALSE)*dnorm(t)
  }
  cut1 <- (l1-q$mu)/q$sm
  cut2 <- (-l1-q$mu)/q$sm
  cut0 <- -q$mu/q$sm
  ppp <- integrate_piece(pp,cut1,Inf)
  pnn <- integrate_piece(nn,-Inf,cut2)
  pop <- integrate_piece(op,-Inf,cut0)+integrate_piece(op,cut0,Inf)
  c(p_positive=ppp,p_support=min(1,ppp+pnn+pop),
    p_negative=pnn,p_opposite=pop)
}

# Independent numerical implementation: enumerate all nine active/sign patterns.
# No use of the theoretical both-active probability in determining selections.
solve_kkt <- function(M,D,rho,l1,l2,tol=1e-10) {
  z1 <- M+D; z2 <- M-D; N <- length(M)
  stopifnot(length(D)==N)
  a <- 1+rho+l2; b <- 1-rho+l2
  x <- y <- rep(NA_real_,N)
  assign_if <- function(ok,u,v) {
    idx <- which(is.na(x) & ok)
    x[idx] <<- u[idx]; y[idx] <<- v[idx]
  }
  zero <- rep(0,N)
  assign_if(abs(z1)<=l1 & abs(z2)<=l1,zero,zero)
  for (s in c(-1,1)) {
    u <- (z1-l1*s)/(1+l2)
    assign_if(s*u>0 & abs(z2-rho*u)<=l1+tol,u,zero)
    v <- (z2-l1*s)/(1+l2)
    assign_if(s*v>0 & abs(z1-rho*v)<=l1+tol,zero,v)
  }
  for (s in c(-1,1)) for (t in c(-1,1)) {
    sum_beta <- (2*M-l1*(s+t))/a
    diff_beta <- (2*D-l1*(s-t))/b
    u <- (sum_beta+diff_beta)/2; v <- (sum_beta-diff_beta)/2
    assign_if(s*u>0 & t*v>0,u,v)
  }
  if (anyNA(x) || anyNA(y)) stop("No KKT pattern found.")
  # Check residual KKT conditions for every solution.
  r1 <- z1-(1+l2)*x-rho*y
  r2 <- z2-rho*x-(1+l2)*y
  err1 <- ifelse(x==0,pmax(abs(r1)-l1,0),abs(r1-l1*sign(x)))
  err2 <- ifelse(y==0,pmax(abs(r2)-l1,0),abs(r2-l1*sign(y)))
  stopifnot(max(err1,err2)<1e-7)
  cbind(beta1=x,beta2=y)
}

jaccard <- function(A,B) {
  union <- rowSums(A | B)
  ifelse(union==0,1,rowSums(A & B)/pmax(union,1))
}

run_scenario <- function(n,rho,theta,sigma,l1,l2,B,study,delta=NA_real_,
                         gamma=NA_real_) {
  q <- score_parameters(n,rho,theta,sigma,l1,l2)
  # Shared design, independently drawn errors for each replicate and its partner.
  fit <- solve_kkt(rnorm(B,q$mu,q$sm),rnorm(B,0,q$sd),rho,l1,l2)
  fit2 <- solve_kkt(rnorm(B,q$mu,q$sm),rnorm(B,0,q$sd),rho,l1,l2)
  selected <- fit!=0; selected2 <- fit2!=0
  s <- rowSums(selected)
  pp <- rowSums(fit>0)==2
  pr <- mean(s==2)
  prob <- exact_prob(n,rho,theta,sigma,l1,l2)
  J <- jaccard(selected,selected2)
  sum_err <- rowSums(fit)-theta
  contrast <- fit[,1]-fit[,2]
  # Prediction loss for noiseless conditional mean, not response test MSE.
  pred_loss <- (1+rho)*sum_err^2/2+(1-rho)*contrast^2/2
  coef_loss <- (sum_err^2+contrast^2)/2
  limit_a <- 2*pnorm(theta*q$kappa/sigma)-1
  # A finite-n theoretical parameter inserted in the limiting expression.
  data.frame(study=study,n=n,rho=rho,theta=theta,sigma=sigma,
             lambda1=l1,lambda2=l2,delta=delta,gamma=gamma,B=B,
             kappa=q$kappa,exact_positive=unname(prob["p_positive"]),
             exact_support=unname(prob["p_support"]),
             exact_negative=unname(prob["p_negative"]),
             exact_opposite=unname(prob["p_opposite"]),
             mc_positive=mean(pp),mc_support=pr,
             mc_support_se=sqrt(pr*(1-pr)/B),
             mc_no_selection=mean(s==0),mc_singleton=mean(s==1),
             mean_selected=mean(s),mean_jaccard=mean(J),
             jaccard_se=sd(J)/sqrt(B),
             mean_prediction_loss=mean(pred_loss),
             prediction_loss_se=sd(pred_loss)/sqrt(B),
             mean_coefficient_loss=mean(coef_loss),
             coefficient_loss_se=sd(coef_loss)/sqrt(B),
             asymptotic_support_proxy=limit_a,
             asymptotic_jaccard_proxy=(1+limit_a^2)/2)
}


run_theory <- function() {
  set.seed(seed_for(1))
  # Pilot is a strict subset; full has 360 + 72 = 432 scenarios.
  grid <- expand.grid(n=if(FULL) c(50,100,200,500) else 200,
     rho=if(FULL) c(.5,.9,.95,.99,.999,.9999) else c(.9,.99,.999,.9999),
     theta=if(FULL) c(.5,1,2) else 2,
     lambda2=if(FULL) c(0,.001,.005,.01,.05) else c(0,.005,.05),
     KEEP.OUT.ATTRS=FALSE)
  fixed <- do.call(rbind,lapply(seq_len(nrow(grid)),function(i) {
    g <- grid[i,]; run_scenario(g$n,g$rho,g$theta,1,.1,g$lambda2,
                                CFG$theory_B,"fixed_grid")
  }))
  phase_grid <- expand.grid(n=if(FULL) c(100,250,500,1000,2000,5000) else c(100,500,2000),
       gamma=c(.5,1,1.5,2),h=c(0,1,4),KEEP.OUT.ATTRS=FALSE)
  phase <- do.call(rbind,lapply(seq_len(nrow(phase_grid)),function(i) {
    g <- phase_grid[i,]; rho <- 1-g$n^(-g$gamma)
    l1 <- sqrt(2*1.25*log(2*g$n)/g$n)
    l2 <- g$h*sqrt((1-rho)/g$n)
    z <- run_scenario(g$n,rho,2,1,l1,l2,CFG$theory_B,
                      "local_collinearity",delta=.25,gamma=g$gamma)
    z$h <- g$h
    kinf <- if(g$gamma<1) Inf else if(g$gamma==1) (1+g$h)/sqrt(2) else g$h/sqrt(2)
    z$limiting_support <- 2*pnorm(2*kinf)-1
    z$limiting_jaccard <- (1+z$limiting_support^2)/2
    z
  }))
  # Exact vs MC discrepancy; large standardized discrepancies deserve inspection.
  diag_fun <- function(d) {
    d$mc_minus_exact <- d$mc_support-d$exact_support
    v <- d$exact_support*(1-d$exact_support)/d$B
    d$mc_z <- ifelse(v>0,d$mc_minus_exact/sqrt(pmax(v,1e-300)),NA_real_)
    d
  }
  fixed <- diag_fun(fixed); phase <- diag_fun(phase)
  write_out(fixed,"T02_theory_exact_vs_MC"); write_out(phase,"S01_asymptotic_regimes")
  focus <- subset(fixed,n==200 & theta==2)
  draw_figure("F01_support_vs_correlation",function() {
    p <- sort(unique(focus$lambda2)); cl <- hcl.colors(length(p),"Dark 3")
    plot(-log10(1-focus$rho),focus$exact_support,type="n",ylim=c(0,1),
          xlab=expression(-log[10](1-rho)),ylab="Full support recovery probability")
    for(i in seq_along(p)) {
      z <- focus[focus$lambda2==p[i],]; z <- z[order(z$rho),]
      lines(-log10(1-z$rho),z$exact_support,col=cl[i],lwd=2)
      points(-log10(1-z$rho),z$mc_support,col=cl[i],pch=16)
    }
    legend("bottomleft",paste("lambda2 =",p),col=cl,lwd=2,pch=16,bty="n",cex=.8)
  })
  draw_figure("F02_asymptotic_recovery",function() {
    par(mfrow=c(2,2),mar=c(4,4,2,1))
    cl <- c("#2563A8","#C65D20","#168578")
    for(g in sort(unique(phase$gamma))) {
      z <- phase[phase$gamma==g,]
      plot(z$n,z$mc_support,type="n",log="x",ylim=c(0,1),main=paste("gamma =",g),
           xlab="Sample size",ylab="Support recovery probability")
      for(i in seq_along(sort(unique(z$h)))) {
        h <- sort(unique(z$h))[i]; e <- z[z$h==h,]; e<-e[order(e$n),]
        lines(e$n,e$exact_support,col=cl[i],lwd=2)
        points(e$n,e$mc_support,col=cl[i],pch=16)
        abline(h=e$limiting_support[1],lty=3,col=cl[i])
      }
      legend("bottomleft",c("Lasso","EN: h=1","EN: h=4"),col=cl,lwd=2,pch=16,bty="n",cex=.7)
    }
  },width=8,height=7)
  draw_figure("F03_theory_stability",function() {
    plot(phase$asymptotic_support_proxy,phase$mean_jaccard,xlim=c(0,1),ylim=c(0,1),
         xlab="Support probability (limiting expression at finite n)",
         ylab="Monte Carlo mean Jaccard",pch=16,col=adjustcolor("#2563A8",.4))
    curve((1+x^2)/2,from=0,to=1,add=TRUE,lwd=2,col="#C65D20")
    legend("bottomright",c("Monte Carlo","Asymptotic relationship"),pch=c(16,NA),
           lty=c(NA,1),col=c("#2563A8","#C65D20"),bty="n",cex=.8)
  })
  draw_figure("F04_prediction_vs_estimation",function() {
    par(mfrow=c(1,2),mar=c(4,4,2,1))
    z <- subset(phase,gamma==2); cl <- c("#2563A8","#C65D20","#168578")
    for(metric in c("mean_prediction_loss","mean_coefficient_loss")) {
      plot(z$n,z[[metric]],type="n",log="x",ylim=c(0,max(z[[metric]])*1.05),
        xlab="Sample size",ylab=if(metric=="mean_prediction_loss")
          "Mean signal prediction loss" else "Mean squared coefficient error")
      for(i in seq_along(sort(unique(z$h)))) {
        h <- sort(unique(z$h))[i]; e<-z[z$h==h,]; e<-e[order(e$n),]
        lines(e$n,e[[metric]],col=cl[i],lwd=2,type="b",pch=16)
      }
      legend("topright",c("Lasso","EN: h=1","EN: h=4"),col=cl,lwd=2,bty="n",cex=.75)
    }
  },width=9,height=4)
  invisible(list(fixed=fixed,phase=phase))
}

# Structured high-dimensional extension: fixed normalized null columns
# orthogonal to the active pair. Independently simulate the Gaussian errors
# in the residual subspace; the strict null-score event is precisely the
# all-zero null-block KKT event (up to probability-zero equalities).
run_embedding <- function() {
  set.seed(seed_for(8))
  B<-if(FULL) 2000L else 200L
  grid<-expand.grid(n=if(FULL) c(50,100,200) else 50,
                    rho=c(.9,.99,.999),lambda2=c(0,.005),
                    KEEP.OUT.ATTRS=FALSE)
  z<-lapply(seq_len(nrow(grid)),function(i) {
    g<-grid[i,]; n<-g$n; p<-2*n; delta<-.25
    l1<-sqrt(2*(1+delta)*log(p)/n)
    # In the centered (n-1)-dimensional design space, 2 active
    # dimensions leave n-3 orthogonal coordinates for the null block.
    A<-matrix(rnorm((n-3)*(p-2)),n-3,p-2)
    A<-sweep(A,2,sqrt(colSums(A^2)/n),"/")
    null_scores<-crossprod(A,matrix(rnorm((n-3)*B),n-3,B))/n
    no_null<-apply(abs(null_scores),2,max)<l1
    q<-score_parameters(n,g$rho,2,1,l1,g$lambda2)
    fit<-solve_kkt(rnorm(B,q$mu,q$sm),rnorm(B,0,q$sd),g$rho,l1,g$lambda2)
    active<-rowSums(fit!=0)==2
    ep<-exact_prob(n,g$rho,2,1,l1,g$lambda2)
    data.frame(n=n,p=p,rho=g$rho,lambda1=l1,lambda2=g$lambda2,B=B,
      delta=delta,lower_bound_no_false=max(0,1-2*p^-delta),
      empirical_no_false=mean(no_null),
      empirical_no_false_mcse=sqrt(mean(no_null)*(1-mean(no_null))/B),
      exact_active_pair=unname(ep["p_support"]),
      empirical_full_support=mean(no_null & active),
      empirical_full_support_mcse=sqrt(mean(no_null & active)*(1-mean(no_null & active))/B),
      product_estimate=mean(no_null)*unname(ep["p_support"]))
  })
  write_out(do.call(rbind,z),"S07_structured_high_dimensional_embedding")
}

# ---- 2. Leakage-free penalized regression utilities ------------------------
# All preprocessing is learned ONLY from the training partition of each fit.
# X uses population SD (1/n); y is scaled so tuning is dimensionless.
# Constant columns are dropped within the training partition and mapped back.
prepare_training <- function(X,y) {
  X <- as.matrix(X); y <- as.numeric(y)
  stopifnot(nrow(X)==length(y),all(is.finite(X)),all(is.finite(y)))
  mu <- colMeans(X); xc <- sweep(X,2,mu,"-")
  sx <- sqrt(colMeans(xc^2)); keep <- which(is.finite(sx) & sx>1e-12)
  if(length(keep)<2L) stop("Fewer than two nonconstant training predictors.")
  zz <- sweep(xc[,keep,drop=FALSE],2,sx[keep],"/")
  ym <- mean(y); ys <- sqrt(mean((y-ym)^2))
  if(!is.finite(ys) || ys<=1e-12) stop("Constant training response.")
  list(z=zz, y=(y-ym)/ys, keep=keep, p=ncol(X), mu=mu[keep], sx=sx[keep],
       ym=ym,ys=ys)
}
transform_x <- function(X,prep)
  sweep(sweep(as.matrix(X)[,prep$keep,drop=FALSE],2,prep$mu,"-"),2,prep$sx,"/")
ridge_weights <- function(prep) {
  Z <- prep$z; n <- nrow(Z)
  # Dual ridge solution; avoids inversion of a p x p matrix.
  ridge_beta <- drop(crossprod(Z,solve(tcrossprod(Z)/n+
                         diag(CFG$ridge,n),prep$y)))/n
  w <- (abs(ridge_beta)+CFG$weight_epsilon)^(-CFG$adaptive_gamma)
  w <- w/mean(w)
  w <- pmin(pmax(w,.1),10)
  w/mean(w)
}
fold_ids <- function(n,K) {
  K <- min(as.integer(K),n)
  if(K<2L) stop("Too few observations for CV.")
  sample(rep(seq_len(K),length.out=n))
}
is_adaptive <- function(method) startsWith(method,"Adaptive")
alpha_grid <- function(method) if(grepl("Elastic Net",method,fixed=TRUE)) CFG$alphas else 1

# Exact adaptive Elastic Net objective on standardized X,y:
# RSS/(2n)+lambda*[alpha*sum(w*abs(beta))+(1-alpha)*sum(beta^2)/2].
# glmnet ordinarily weights BOTH penalties. To weight only L1, set
# beta_j=w_j*gamma_j, design Z_j*w_j, penalty.factor=w_j^2, and multiply
# glmnet lambda by mean(w^2) (glmnet normalizes penalty.factor to sum p).
# With w=1 this reduces to the ordinary Elastic Net/Lasso.
# Numerical certificates on the intended standardized, untransformed objective.
# Dual variables u use loss ||y-Z*beta||^2/(2n): dual = y'u - n||u||^2/2 - g*(Z'u).
# For Lasso, scale the residual dual variable to enforce weighted L1 feasibility.
# For Elastic Net, g* is the quadratic conjugate of the weighted penalty.
path_certificates <- function(Z,y,B,lambda,alpha,w) {
  n<-nrow(Z); E<-matrix(y,n,ncol(B))-Z%*%B
  U<-E/n; C<-crossprod(Z,U)
  l1<-outer(w,lambda*alpha); l2<-lambda*(1-alpha)
  grad<- -C+sweep(B,2,l2,"*")
  err<-ifelse(abs(B)>CFG$zero_tol,abs(grad+l1*sign(B)),pmax(abs(grad)-l1,0))
  kkt<-apply(err,2,max)
  kkt_tol<-CFG$kkt_abs+CFG$kkt_relative*lambda*alpha*max(w)
  primal<-colSums(E^2)/(2*n)+colSums(l1*abs(B))+l2*colSums(B^2)/2
  if(alpha==1) {
    ratios<-apply(abs(C)/pmax(l1,1e-300),2,max)
    scale<-pmin(1,1/pmax(ratios,1e-300))
    U<-sweep(U,2,scale,"*")
    conj<-rep(0,length(lambda))
  } else {
    conj<-colSums(pmax(abs(C)-l1,0)^2)/(2*l2)
  }
  dual<-colSums(U*matrix(y,n,ncol(U)))-n*colSums(U^2)/2-conj
  gap<-primal-dual
  gap_tol<-CFG$dual_gap_tol*pmax(1,abs(primal))
  ok<-all(is.finite(c(kkt,gap))) && all(kkt<=kkt_tol) &&
      all(gap>=-1e-8) && all(gap<=gap_tol)
  list(kkt=kkt,gap=gap,kkt_tol=kkt_tol,gap_tol=gap_tol,ok=ok)
}
log_solver <- function(context,alpha,attempt,thresh,maxit,n,p,nlambda,
                       accepted,kkt=NA_real_,gap=NA_real_,note="") {
  path<-file.path(OUT,"metadata","solver_diagnostics.csv")
  row<-data.frame(time=format(Sys.time(),"%Y-%m-%d %H:%M:%S"),
    context=context,alpha=alpha,attempt=attempt,thresh=thresh,maxit=maxit,
    n=n,p=p,nlambda=nlambda,accepted=accepted,max_kkt=kkt,max_duality_gap=gap,
    note=note,stringsAsFactors=FALSE)
  write.table(row,path,sep=",",row.names=FALSE,col.names=!file.exists(path),
              append=file.exists(path),qmethod="double")
}
# Low-dimensional residual-dual solutions for highly collinear Corn spectra.
# For weighted Lasso, r solves min ||r-y||^2/2 s.t. |Z'r| <= n*lambda*w.
# The original primal coefficients follow from the QP constraint multipliers;
# no new ridge penalty, screening, jitter, or predictor removal is introduced.
corn_lasso_dual_path <- function(Z,y,w,lambda) {
  n<-nrow(Z);p<-ncol(Z);B<-matrix(0,p,length(lambda))
  # Normalize constraints for numerical accuracy. With A=Z/(sqrt(n)*w),
  # lower inequalities -sqrt(n)*lambda yield exactly the weighted constraints.
  A<-sweep(Z,2,sqrt(n)*w,"/")
  Q<-cbind(A,-A)
  g0<-abs(drop(crossprod(Z,y)))/(n*w)
  for(j in seq_along(lambda)) {
    if(max(g0)<=lambda[j]*(1+1e-12)) next
    sol<-quadprog::solve.QP(Dmat=diag(n),dvec=y,Amat=Q,
                            bvec=rep(-sqrt(n)*lambda[j],2*p),meq=0L)
    mu<-sol$Lagrangian
    if(length(mu)!=2*p || any(!is.finite(mu))) stop("Invalid QP multipliers.")
    B[,j]<-(mu[p+seq_len(p)]-mu[seq_len(p)])/(sqrt(n)*w)
    # Check residual reconstruction using both the primal and dual solutions.
    if(max(abs(y-drop(Z%*%B[,j])-sol$solution))>1e-5)
      stop("QP residual reconstruction failed at lambda grid point ",j)
  }
  B
}

# For Elastic Net with unweighted L2, minimize the smooth, strictly convex
# residual-dual objective:
#  ||r-y||^2/2 + sum((|Z'r|-n*l1*w)_+^2)/(2*n*l2).
# The gradient is r-y+Z*beta. Use damped active-set Newton steps (n x n),
# warm-starting residuals along the very same requested lambda grid.
corn_en_dual_path <- function(Z,y,w,lambda,alpha) {
  n<-nrow(Z);p<-ncol(Z);B<-matrix(0,p,length(lambda));r<-y
  for(j in seq_along(lambda)) {
    t1<-n*lambda[j]*alpha*w;t2<-n*lambda[j]*(1-alpha)
    if(t2<=0) stop("Dual EN requires positive L2 penalty.")
    evaluate<-function(r) {
      z<-drop(crossprod(Z,r))
      exceed<-pmax(abs(z)-t1,0)
      b<-sign(z)*exceed/t2
      list(value=sum((r-y)^2)/2+sum(exceed^2)/(2*t2),
           b=b,gradient=r-y+drop(Z%*%b),active=which(exceed>0))
    }
    for(it in seq_len(200L)) {
      v<-evaluate(r);if(max(abs(v$gradient))<=1e-8) break
      H<-diag(n)
      if(length(v$active)) H<-H+tcrossprod(Z[,v$active,drop=FALSE])/t2
      direction<-drop(solve(H,-v$gradient))
      slope<-sum(v$gradient*direction)
      if(!is.finite(slope) || slope>=0) stop("Invalid EN dual descent direction.")
      step<-1;accepted<-FALSE
      for(ls in seq_len(60L)) {
        candidate<-r+step*direction
        vv<-evaluate(candidate)
        if(vv$value<=v$value+1e-4*step*slope+1e-12*max(1,abs(v$value))) {
          r<-candidate;accepted<-TRUE;break
        }
        step<-step/2
      }
      if(!accepted) break
    }
    B[,j]<-evaluate(r)$b
  }
  B
}

fit_path <- function(prep,w,alpha,fractions,Znew=NULL,context="unspecified") {
  Z<-prep$z;n<-nrow(Z)
  lambda_max<-max(abs(drop(crossprod(Z,prep$y))/n)/(alpha*w))
  if(!is.finite(lambda_max) || lambda_max<=0) lambda_max<-1e-8
  nominal<-lambda_max*fractions
  # Use the residual-dual solver first for Corn. If the solver or independent
  # certificates fail, use the unchanged glmnet retries below.
  if(startsWith(context,"Corn ")) {
    label<-if(alpha==1) "Corn weighted Lasso dual QP" else "Corn weighted EN dual Newton"
    b<-tryCatch(if(alpha==1) corn_lasso_dual_path(Z,prep$y,w,nominal)
                else corn_en_dual_path(Z,prep$y,w,nominal,alpha),error=function(e)e)
    if(inherits(b,"error")) {
      log_solver(context,alpha,0L,NA_real_,NA_integer_,n,ncol(Z),0L,FALSE,
                 note=paste(label,conditionMessage(b),sep=": "))
      message("  Dual solver fallback: ",context," alpha=",alpha)
    } else {
      cert<-path_certificates(Z,prep$y,b,nominal,alpha,w)
      log_solver(context,alpha,0L,NA_real_,NA_integer_,n,ncol(Z),length(nominal),
                 cert$ok,max(cert$kkt),max(cert$gap),note=label)
      if(cert$ok) {
        pred<-if(is.null(Znew)) NULL else prep$ym+prep$ys*(Znew%*%b)
        return(list(beta=b,pred=pred,lambda=nominal,
                    size=colSums(abs(b)>CFG$zero_tol)))
      }
      message("  Dual certificate fallback: ",context," alpha=",alpha)
    }
  }
  # Lasso can use weighted L1 directly; this avoids unnecessary rescaling
  # of extremely collinear columns. Elastic Net preserves unweighted L2
  # via the original exact change of variables.
  if(alpha==1) {
    Xfit<-Z; pf<-w; scale_penalty<-mean(w); multiplier<-rep(1,length(w))
  } else {
    Xfit<-sweep(Z,2,w,"*");pf<-w^2;scale_penalty<-mean(w^2);multiplier<-w
  }
  requested<-nominal*scale_penalty
  attempts<-data.frame(thresh=c(1e-7,1e-9,1e-10),
                       maxit=c(1000000L,3000000L,5000000L))
  modern<-"control" %in% names(formals(glmnet::glmnet))
  for(j in seq_len(nrow(attempts))) {
    th<-attempts$thresh[j];mi<-attempts$maxit[j]
    if(j>1) message("  Solver retry ",j,"/3: ",context," alpha=",alpha)
    warn<-character(0)
    # For Corn's 700 columns, the covariance engine can avoid repeatedly
    # recomputing inner products; try naive on the second attempt if necessary.
    engine<-if(ncol(Z)<=1000L && j!=2L) "covariance" else "naive"
    args<-list(x=Xfit,y=prep$y,family="gaussian",alpha=alpha,lambda=requested,
               penalty.factor=pf,standardize=FALSE,intercept=FALSE,
               type.gaussian=engine)
    if(modern) args$control<-list(thresh=th,maxit=mi,fdev=0,devmax=1)
    else {args$thresh<-th;args$maxit<-mi}
    gl<-tryCatch(withCallingHandlers(do.call(glmnet::glmnet,args),
                 warning=function(e){warn<<-c(warn,conditionMessage(e));invokeRestart("muffleWarning")}),
                 error=function(e)e)
    if(inherits(gl,"error")) {
      log_solver(context,alpha,j,th,mi,n,ncol(Z),0L,FALSE,
                 note=paste(c(warn,conditionMessage(gl)),collapse=" | "))
      next
    }
    complete<-length(gl$lambda)==length(requested) &&
      all(is.finite(gl$lambda)) &&
      max(abs(gl$lambda-requested)/pmax(requested,1e-15))<=1e-6 &&
      (is.null(gl$jerr) || gl$jerr==0L)
    if(!complete) {
      log_solver(context,alpha,j,th,mi,n,ncol(Z),length(gl$lambda),FALSE,
                 note=paste(c(warn,paste("Incomplete path/jerr",gl$jerr)),collapse=" | "))
      next
    }
    b<-sweep(as.matrix(gl$beta),1,multiplier,"*")
    cert<-path_certificates(Z,prep$y,b,nominal,alpha,w)
    log_solver(context,alpha,j,th,mi,n,ncol(Z),length(gl$lambda),cert$ok,
               max(cert$kkt),max(cert$gap),paste(warn,collapse=" | "))
    if(cert$ok) {
      pred<-if(is.null(Znew)) NULL else prep$ym+prep$ys*(Znew%*%b)
      return(list(beta=b,pred=pred,lambda=nominal,
                  size=colSums(abs(b)>CFG$zero_tol)))
    }
  }
  if(!startsWith(context,"Corn ")) {
    b<-tryCatch(if(alpha==1) corn_lasso_dual_path(Z,prep$y,w,nominal)
                else corn_en_dual_path(Z,prep$y,w,nominal,alpha),error=function(e)e)
    if(inherits(b,"error")) {
      log_solver(context,alpha,4L,NA_real_,NA_integer_,n,ncol(Z),0L,FALSE,
                 note=paste("Residual-dual fallback:",conditionMessage(b)))
    } else {
      cert<-path_certificates(Z,prep$y,b,nominal,alpha,w)
      log_solver(context,alpha,4L,NA_real_,NA_integer_,n,ncol(Z),length(nominal),
                 cert$ok,max(cert$kkt),max(cert$gap),note="Residual-dual fallback")
      if(cert$ok) {
        pred<-if(is.null(Znew)) NULL else prep$ym+prep$ys*(Znew%*%b)
        return(list(beta=b,pred=pred,lambda=nominal,
                    size=colSums(abs(b)>CFG$zero_tol)))
      }
    }
  }
  stop("No complete numerically certified lambda path after solver attempts: ",
       context,"; alpha=",alpha,". See ",file.path(OUT,"metadata","solver_diagnostics.csv"))
}

# Tune alpha and relative lambda via identical inner folds for all methods.
# Each fold derives its own lambda_max, standardization, and adaptive weights.
# Sparse-1SE: among candidates within one SE of the CV-min candidate, choose
# the smallest mean fold model size (ties: larger fraction, then lower CV MSE).
# This is an explicitly defined size-based 1-SE sensitivity, not cv.glmnet's
# single-alpha lambda.1se.
fit_all_methods <- function(X,y,Xnew,foldid=NULL,context="fit") {
  X<-as.matrix(X); Xnew<-as.matrix(Xnew); y<-as.numeric(y)
  stopifnot(ncol(X)==ncol(Xnew))
  if(is.null(foldid)) foldid<-fold_ids(nrow(X),CFG$inner_K)
  folds <- sort(unique(foldid)); K<-length(folds)
  preps <- lapply(folds,function(k) {
    tr<-foldid!=k; va<-!tr
    p<-prepare_training(X[tr,,drop=FALSE],y[tr])
    list(prep=p,validation=transform_x(X[va,,drop=FALSE],p),
         y=y[va],w=ridge_weights(p))
  })
  fp<-prepare_training(X,y); fw<-ridge_weights(fp)
  Zn<-transform_x(Xnew,fp)
  f<-CFG$fractions; nf<-length(f)
  output<-list(); tune<-list()
  for(method in METHODS) {
    message("    ",context," | ",method)
    alphas<-alpha_grid(method)
    scores<-lapply(alphas,function(alpha) {
      foldloss<-matrix(NA_real_,K,nf); sizes<-foldloss
      for(i in seq_len(K)) {
        e<-preps[[i]]
        w<-if(is_adaptive(method)) e$w else rep(1,length(e$prep$keep))
        fit<-fit_path(e$prep,w,alpha,f,Znew=e$validation,
                       context=paste(context,method,"inner",i,sep=" / "))
        foldloss[i,]<-colMeans((fit$pred-e$y)^2)
        sizes[i,]<-fit$size
      }
      data.frame(alpha=alpha,fraction=f,cv_mse=colMeans(foldloss),
                 cv_se=apply(foldloss,2,sd)/sqrt(K),mean_fold_size=colMeans(sizes))
    })
    score<-do.call(rbind,scores)
    best<-which.min(score$cv_mse)
    elig<-which(score$cv_mse<=score$cv_mse[best]+score$cv_se[best])
    ord<-order(score$mean_fold_size[elig],-score$fraction[elig],score$cv_mse[elig])
    picked<-setNames(c(best,elig[ord[1]]),RULES)
    score$method<-method
    score$cv_min_selected<-seq_len(nrow(score))==picked[1]
    score$sparse_1se_selected<-seq_len(nrow(score))==picked[2]
    tune[[method]]<-score
    w<-if(is_adaptive(method)) fw else rep(1,length(fp$keep))
    # Cache final paths by alpha so the two selection rules reuse fits.
    cache<-list()
    for(rule in RULES) {
      q<-score[picked[[rule]],]; akey<-as.character(q$alpha)
      if(is.null(cache[[akey]])) cache[[akey]]<-fit_path(fp,w,q$alpha,f,Znew=Zn,
          context=paste(context,method,"refit",sep=" / "))
      fit<-cache[[akey]]; j<-match(q$fraction,f)
      bz<-fit$beta[,j]; sel<-rep(FALSE,ncol(X))
      sel[fp$keep]<-abs(bz)>CFG$zero_tol
      rawbeta<-numeric(ncol(X)); rawbeta[fp$keep]<-bz*fp$ys/fp$sx
      intercept<-fp$ym-sum(rawbeta[fp$keep]*fp$mu)
      output[[paste(method,rule,sep="|")]]<-list(method=method,rule=rule,
        pred=drop(fit$pred[,j]),beta=rawbeta,selected=sel,intercept=intercept,
        alpha=q$alpha,fraction=q$fraction,lambda=fit$lambda[j],
        cv_mse=q$cv_mse)
      stopifnot(max(abs(drop(Xnew%*%rawbeta)+intercept-drop(fit$pred[,j])))<
                  1e-6*max(1,max(abs(fit$pred[,j]))))
    }
  }
  list(fits=output,tuning=do.call(rbind,tune))
}
# Check transformed weighted fit satisfies original KKT conditions in a toy case.
check_weighted_kkt <- function() {
  set.seed(seed_for(9)); X<-matrix(rnorm(30*12),30,12); y<-drop(X[,1:3]%*%c(1,-1,.5))+rnorm(30)
  prep<-prepare_training(X,y); w<-ridge_weights(prep); alpha<-.4
  fit<-fit_path(prep,w,alpha,c(1,.5,.1),context="weighted-KKT-self-check"); b<-fit$beta[,3]; lam<-fit$lambda[3]
  grad<-drop(crossprod(prep$z,prep$z%*%b-prep$y))/nrow(X)+lam*(1-alpha)*b
  err<-ifelse(abs(b)>CFG$zero_tol,abs(grad+lam*alpha*w*sign(b)),
              pmax(abs(grad)-lam*alpha*w,0))
  if(max(err)>CFG$kkt_abs+CFG$kkt_relative*lam*alpha*max(w))
    stop("Weighted Elastic Net KKT check failed: ",max(err))
  message("Weighted Elastic Net KKT self-check passed.")
}

# ---- 3. Performance and stability metrics ----------------------------------
regression_metrics <- function(y,pred) {
  mse<-mean((y-pred)^2); denom<-sum((y-mean(y))^2)
  c(MSE=mse,RMSE=sqrt(mse),MAE=mean(abs(y-pred)),
    R2=if(denom>0) 1-sum((y-pred)^2)/denom else NA_real_)
}
support_metrics <- function(selected,truth) {
  tp<-sum(selected & truth); fp<-sum(selected & !truth); fn<-sum(!selected & truth)
  c(TPR=tp/max(sum(truth),1),FDP=fp/max(sum(selected),1),
    F1=if(2*tp+fp+fn>0) 2*tp/(2*tp+fp+fn) else 0,
    Exact=as.numeric(all(selected==truth)),Size=sum(selected))
}
jaccard_one <- function(a,b) {
  u<-sum(a|b); if(u==0) 1 else sum(a&b)/u
}
pairwise_jaccard <- function(S) {
  if(nrow(S)<2) return(NA_real_)
  z<-tcrossprod(1*S); sizes<-rowSums(S); unions<-outer(sizes,sizes,"+")-z
  J<-ifelse(unions==0,1,z/pmax(unions,1))
  mean(J[upper.tri(J)])
}
# Nogueira et al. (2018): chance-corrected stability; undefined for all-empty
# or all-full ensembles (NA, do not manufacture a value).
nogueira <- function(S) {
  B<-nrow(S); if(B<2) return(NA_real_)
  pi<-colMeans(S); kbar<-mean(pi); d<-kbar*(1-kbar)
  if(d<=0) return(NA_real_)
  1-(B/(B-1))*mean(pi*(1-pi))/d
}
# Per-replicate MC SE; real repeats are dependent, use descriptive SD only.
summarize_by <- function(dat,groups,metrics,mc=FALSE) {
  # split using explicit grouping key and retain all group columns verbatim
  keys<-do.call(paste,c(dat[groups],sep="\r"))
  do.call(rbind,lapply(split(seq_len(nrow(dat)),keys),function(ix) {
    z<-dat[ix,,drop=FALSE]; out<-z[1,groups,drop=FALSE]
    out$N<-nrow(z)
    for(v in metrics) {
      x<-z[[v]]; x<-x[is.finite(x)]
      out[[paste0(v,"_mean")]]<-if(length(x)) mean(x) else NA_real_
      out[[paste0(v,"_sd")]]<-if(length(x)>1) sd(x) else NA_real_
      if(mc) out[[paste0(v,"_mcse")]]<-if(length(x)>1) sd(x)/sqrt(length(x)) else NA_real_
    }
    out
  }))
}

# ---- 4. Simulation II: random high-dimensional design ----------------------
# Main design: correlated active predictors plus correlated null proxies.
# A targeted scenario grid, not a full factorial. Active indices are 1:s.
simulation_grid <- function() {
  # Reference setting crossed with correlation (independent appears once).
  ref<-rbind(data.frame(n=200,p=1000,s=10,structure="independent",rho=0),
       expand.grid(n=200,p=1000,s=10,structure=c("toeplitz","block"),
                   rho=c(.5,.9,.99),KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE))
  extra<-rbind(data.frame(n=c(100,500,100,200),p=c(500,2000,1000,2000),
                         s=c(5,20,10,10),structure="toeplitz",rho=.9),
               data.frame(n=c(100,500,100,200),p=c(500,2000,1000,2000),
                         s=c(5,20,10,10),structure="block",rho=.9))
  grid<-rbind(ref,extra)
  grid$signal<-"equal"
  hetero<-subset(grid,n==200 & p==1000 & rho==.9)
  hetero$signal<-"heterogeneous"
  grid<-rbind(grid,hetero)
  if(!FULL) {
    grid<-grid[c(1,4,5),,drop=FALSE]
    grid$n<-100;grid$p<-500;grid$s<-5
  }
  grid$id<-sprintf("S%02d",seq_len(nrow(grid)))
  grid[,c("id","n","p","s","structure","rho","signal")]
}
generate_X <- function(n,p,structure,rho,block_size=25L) {
  if(structure=="independent") return(matrix(rnorm(n*p),n,p))
  if(structure=="toeplitz") {
    Z<-matrix(rnorm(n*p),n,p)
    for(j in 2:p) Z[,j]<-rho*Z[,j-1]+sqrt(1-rho^2)*Z[,j]
    return(Z)
  }
  if(structure=="block") {
    Z<-matrix(rnorm(n*p),n,p)*sqrt(1-rho)
    for(start in seq(1L,p,by=block_size)) {
      j<-start:min(p,start+block_size-1L)
      Z[,j]<-Z[,j,drop=FALSE]+sqrt(rho)*rnorm(n)
    }
    return(Z)
  }
  stop("Unknown covariance structure.")
}
true_beta <- function(g) {
  s<-g$s; b<-if(g$signal=="equal") rep(1,s) else seq(.5,1.5,length.out=s)
  idx<-seq_len(s)
  G<-switch(as.character(g$structure), independent=diag(s),
       toeplitz=g$rho^abs(outer(idx,idx,"-")),
       block={L<-outer((idx-1L)%/%25L,(idx-1L)%/%25L,"==")
              G<-g$rho*L; diag(G)<-1;G})
  b<-b*sqrt(CFG$snr/drop(crossprod(b,G%*%b)))
  c(b,rep(0,g$p-s))
}
one_sim_rep <- function(g,replicate) {
  b<-true_beta(g); truth<-b!=0
  Xtest<-generate_X(CFG$test_n,g$p,g$structure,g$rho)
  signal<-drop(Xtest%*%b); ytest<-signal+rnorm(CFG$test_n)
  fits<-lapply(1:2,function(k) {
    X<-generate_X(g$n,g$p,g$structure,g$rho)
    y<-drop(X%*%b)+rnorm(g$n)
    fit_all_methods(X,y,Xtest,context=paste("Simulation",g$id,"rep",replicate,"fit",k))$fits
  })
  rows<-list(); selectors<-list()
  for(key in names(fits[[1]])) {
    a<-fits[[1]][[key]]; cfit<-fits[[2]][[key]]
    metrics<-lapply(list(a,cfit),function(z) {
      c(regression_metrics(ytest,z$pred),
        support_metrics(z$selected,truth),
        SignalMSE=mean((signal-z$pred)^2),
        CoefL2sq=sum((z$beta-b)^2))
    })
    # The independent pair is the unit for Monte Carlo uncertainty.
    avg<-(metrics[[1]]+metrics[[2]])/2
    rows[[key]]<-cbind(g,data.frame(replicate=replicate,method=a$method,rule=a$rule,
           Jaccard=jaccard_one(a$selected,cfit$selected)),
           as.data.frame(as.list(avg)))
    selectors[[key]]<-rbind(a$selected,cfit$selected)
  }
  list(metrics=do.call(rbind,rows),selected=selectors)
}
run_simulation <- function() {
  grid<-simulation_grid(); grid$SNR<-CFG$snr; grid$noise_sd<-1
  write_out(grid,"T01_simulation_configurations")
  all_metrics<-list(); all_stability<-list()
  for(i in seq_len(nrow(grid))) {
    g<-grid[i,,drop=FALSE]
    message("Simulation ",g$id,": ",g$structure," rho=",g$rho)
    rep_out<-lapply(seq_len(CFG$sim_R),function(r) {
      path<-file.path(OUT,"checkpoints",sprintf("sim_%s_%04d.rds",g$id,r))
      if(r==1L || r==CFG$sim_R || r%%10L==0L)
        message("  Scenario ",i,"/",nrow(grid)," | pair ",r,"/",CFG$sim_R,
                if(file.exists(path)) " (checkpoint exists)" else " (new fit)")
      checkpoint(path,list(version=1L,cfg=CFG,grid=g,r=r,glmnet=as.character(packageVersion("glmnet")),quadprog=as.character(packageVersion("quadprog"))),
                 function(){set.seed(seed_for(2,i,r));one_sim_rep(g,r)})
    })
    d<-do.call(rbind,lapply(rep_out,function(z)z$metrics)); all_metrics[[i]]<-d
    st<-lapply(names(rep_out[[1]]$selected),function(key) {
      S<-do.call(rbind,lapply(rep_out,function(z)z$selected[[key]]))
      rr<-strsplit(key,"|",fixed=TRUE)[[1]]
      cbind(g,data.frame(method=rr[1],rule=rr[2],N_fits=nrow(S),
                        Nogueira=nogueira(S),PairwiseJaccard=pairwise_jaccard(S),
                        MeanSize=mean(rowSums(S))))
    })
    all_stability[[i]]<-do.call(rbind,st)
  }
  raw<-do.call(rbind,all_metrics); stab<-do.call(rbind,all_stability)
  groups<-c("id","n","p","s","structure","rho","signal","method","rule")
  metrics<-c("RMSE","MAE","MSE","R2","SignalMSE","CoefL2sq","TPR","FDP","F1","Exact","Size","Jaccard")
  sm<-summarize_by(raw,groups,metrics,mc=TRUE)
  sm<-merge(sm,stab[,c("id","method","rule","Nogueira","PairwiseJaccard","N_fits")],
            by=c("id","method","rule"),sort=FALSE)
  write_out(raw,"simulation_replicate_metrics","raw")
  write_out(stab,"simulation_ensemble_stability")
  write_out(subset(sm,rule=="CV-min"),"T03_high_dimensional_main")
  write_out(subset(sm,rule=="Sparse-1SE"),"S02_high_dimensional_sparse_sensitivity")
  # Paired comparisons against Lasso on identical generated replications.
  contrasts<-list()
  for(rule in RULES) for(method in setdiff(METHODS,"Lasso")) {
    a<-raw[raw$rule==rule & raw$method==method,,drop=FALSE]
    b<-raw[raw$rule==rule & raw$method=="Lasso",,drop=FALSE]
    key<-c("id","replicate")
    d<-merge(a,b,by=key,suffixes=c(".method",".lasso"))
    row<-data.frame(id=d$id,replicate=d$replicate,rule=rule,method=method)
    for(m in metrics) row[[m]]<-d[[paste0(m,".method")]]-d[[paste0(m,".lasso")]]
    contrasts[[paste(rule,method)]]<-row
  }
  cr<-do.call(rbind,contrasts)
  write_out(summarize_by(cr,c("id","rule","method"),metrics,mc=TRUE),
            "S03_paired_method_minus_lasso")
  draw_figure("SFig01_simulation_prediction_stability",function() {
    z<-subset(sm,rule=="CV-min")
    plot(z$RMSE_mean,z$Jaccard_mean,pch=16,col=COLS[z$method],
         xlab="Mean test RMSE",ylab="Mean independent-pair Jaccard",ylim=c(0,1))
    text(z$RMSE_mean,z$Jaccard_mean,labels=z$id,pos=3,cex=.55,col=COLS[z$method])
    legend("bottomright",METHODS,col=COLS,pch=16,bty="n",cex=.75)
  })
  invisible(sm)
}

# ---- 5. Real datasets: original CRAN package RData files --------------------
# glmnet and quadprog are required; no archived data package installation. Download the unchanged data files from the public
# CRAN package mirrors if they are missing; cache them under Paper2/data.
# MD5 checks are from byte-verified files whose Git blob IDs were confirmed.
DATA_SOURCES <- data.frame(
  object=c("corn","riboflavin"),
  filename=c("corn.RData","riboflavin.RData"),
  package=c("FRegSigCom","hdi"),
  url=c("https://raw.githubusercontent.com/cran/FRegSigCom/master/data/corn.RData",
        "https://raw.githubusercontent.com/cran/hdi/master/data/riboflavin.RData"),
  md5=c("007ab22cad3cd612e301e1235beb614d",
        "2ea5489eabefbaa5ff1fe91d28b2b509"),
  stringsAsFactors=FALSE
)
load_original_rdata <- function(spec) {
  dir.create("data",recursive=TRUE,showWarnings=FALSE)
  dest<-file.path("data",spec$filename)
  valid<-function(path) file.exists(path) &&
    identical(tolower(unname(tools::md5sum(path))),spec$md5)
  if(!file.exists(dest)) {
    tmp<-tempfile(pattern="rdata_",tmpdir="data",fileext=".RData")
    on.exit(unlink(tmp),add=TRUE)
    old_timeout<-getOption("timeout")
    options(timeout=max(180,old_timeout))
    on.exit(options(timeout=old_timeout),add=TRUE)
    message("Downloading original data: ",spec$filename)
    status<-tryCatch(utils::download.file(spec$url,tmp,mode="wb",quiet=FALSE),
                     error=function(e) {message(conditionMessage(e));1L})
    if(!identical(as.integer(status),0L) || !valid(tmp))
      stop("Download failed or checksum changed. Save the verified file ",
           spec$filename," into ",normalizePath("data")," and rerun. Source: ",spec$url)
    if(!file.rename(tmp,dest)) stop("Cannot move dataset into: ",dest)
  }
  if(!valid(dest)) stop("Checksum mismatch for ",dest,
     ". Move the existing file out of the data directory, then rerun or use the verified original.")
  e<-new.env(parent=baseenv())
  objects<-load(dest,envir=e)
  if(!spec$object %in% objects) stop("Missing expected R object: ",spec$object)
  get(spec$object,envir=e,inherits=FALSE)
}
load_datasets <- function() {
  co<-load_original_rdata(DATA_SOURCES[1,,drop=FALSE])
  ri<-load_original_rdata(DATA_SOURCES[2,,drop=FALSE])
  provenance<-DATA_SOURCES
  provenance$local_md5<-unname(tools::md5sum(file.path("data",provenance$filename)))
  write_out(provenance,"dataset_provenance","metadata")
  X<-as.matrix(co$X); Y<-as.matrix(co$Y)
  stopifnot(identical(dim(X),c(80L,700L)),identical(dim(Y),c(80L,4L)))
  colnames(X)<-paste0("nm_",seq(1100,2498,by=2))
  corn<-list(X=X,y=as.numeric(Y[,3]),dataset="Corn",response="Protein",
             source="FRegSigCom::corn",wavelength=seq(1100,2498,by=2))
  X<-as.matrix(ri$x); y<-as.numeric(ri$y)
  stopifnot(identical(dim(X),c(71L,4088L)),length(y)==71L)
  if(is.null(colnames(X))) colnames(X)<-paste0("gene_",seq_len(ncol(X)))
  colnames(X)<-make.unique(colnames(X))
  ribo<-list(X=X,y=y,dataset="Riboflavin",response="Log-production",
             source="hdi::riboflavin")
  d<-list(Corn=corn,Riboflavin=ribo)
  for(z in d) stopifnot(all(is.finite(z$X)),all(is.finite(z$y)),nrow(z$X)==length(z$y))
  d
}
# Unsupervised descriptive correlation diagnostics. No y is used in heatmaps.
# All distinct predictor pairs are included in the exact correlation summaries.
correlation_description <- function(d) {
  X<-d$X; s<-apply(X,2,sd); keep<-which(s>1e-12)
  X<-X[,keep,drop=FALSE]; Z<-scale(X); p<-ncol(Z)
  # Enumerate all unordered distinct pairs exactly; avoid full p x p matrix.
  N<-p*(p-1)/2
  pair_cor<-numeric(N); pos<-0
  for(i in seq_len(p-1L)) {
    j<-(i+1L):p
    values<-drop(crossprod(Z[,i],Z[,j,drop=FALSE]))/(nrow(Z)-1)
    pair_cor[pos+seq_along(j)]<-values
    pos<-pos+length(j)
  }
  stopifnot(pos==N)
  dsc<-data.frame(dataset=d$dataset,response=d$response,source=d$source,
        n=nrow(d$X),p=ncol(d$X),p_over_n=ncol(d$X)/nrow(d$X),
        zero_variance=sum(s<=1e-12),response_mean=mean(d$y),response_sd=sd(d$y),
        distinct_pairs=N,mean_abs_correlation=mean(abs(pair_cor)),
        median_abs_correlation=median(abs(pair_cor)),
        q90_abs_correlation=unname(quantile(abs(pair_cor),.9)),
        fraction_abs_cor_gt_09=mean(abs(pair_cor)>.9),
        fraction_abs_cor_gt_099=mean(abs(pair_cor)>.99))
  sel<-unique(round(seq(1,p,length.out=min(70,p))))
  C<-cor(X[,sel,drop=FALSE]); nm<-colnames(X)[sel]
  rownames(C)<-colnames(C)<-nm
  write_out(data.frame(feature=rownames(C),C,check.names=FALSE),
            paste0("correlation_subset_",d$dataset),"raw")
  filename<-if(d$dataset=="Corn") "F05_corn_correlation" else "F07_riboflavin_correlation"
  draw_figure(filename,function() {
    layout(matrix(c(1,2),1,2),widths=c(5,1))
    par(mar=c(5,5,3,1))
    L<-nrow(C); palette<-hcl.colors(101,"Blue-Red 3")
    image(seq_len(L),seq_len(L),C[,L:1],zlim=c(-1,1),
      col=palette,axes=FALSE,
      xlab="Predictor index (evenly spaced subset)",ylab="Predictor index")
    at<-unique(round(seq(1,L,length.out=5)))
    axis(1,at,labels=keep[sel[at]],cex.axis=.8)
    axis(2,at,labels=keep[sel[L+1-at]],las=1,cex.axis=.8)
    box(); title(main=paste(d$dataset,"correlation matrix"))
    par(mar=c(5,1,3,4))
    v<-seq(-1,1,length.out=101)
    image(c(0,1),v,matrix(v,nrow=1),col=palette,zlim=c(-1,1),axes=FALSE,xlab="",ylab="")
    axis(4,at=c(-1,-.5,0,.5,1),las=1,cex.axis=.8);box()
  })
  dsc
}
# Each outer repeat produces one full OOF prediction vector per method/rule.
# All methods and rules share partitions; no final full-data fit leaks into CV.
one_real_repeat <- function(d,r,data_key) {
  X<-d$X;y<-d$y; n<-nrow(X); K<-CFG$outer_K
  fold<-fold_ids(n,K); keys<-as.vector(outer(METHODS,RULES,paste,sep="|"))
  oof<-matrix(NA_real_,n,length(keys),dimnames=list(NULL,keys))
  details<-list(); selectors<-list(); tune<-list()
  for(k in seq_len(K)) {
    tr<-fold!=k; te<-!tr
    set.seed(seed_for(5,r,k))
    message("  ",d$dataset," repeat ",r,"/",CFG$real_R," outer fold ",k,"/",K)
    path<-file.path(OUT,"checkpoints",sprintf("outer_repeat_%03d_fold_%02d.rds",r,k))
    out<-checkpoint(path,list(version=2L,cfg=CFG,data=data_key,r=r,k=k,fold=fold),function() {
      set.seed(seed_for(5,r,k))
      fit_all_methods(X[tr,,drop=FALSE],y[tr],X[te,,drop=FALSE],
                      context=paste(d$dataset,"repeat",r,"outer",k))
    })
    for(key in names(out$fits)) {
      z<-out$fits[[key]]
      oof[te,key]<-z$pred
      details[[paste(k,key)]]<-data.frame(dataset=d$dataset,repeat_id=r,fold=k,
              method=z$method,rule=z$rule,alpha=z$alpha,fraction=z$fraction,
              lambda=z$lambda,selected=sum(z$selected),inner_cv_mse=z$cv_mse)
    }
    tune[[k]]<-cbind(data.frame(dataset=d$dataset,repeat_id=r,fold=k),out$tuning)
  }
  if(anyNA(oof)) stop("Incomplete outer predictions.")
  rows<-lapply(keys,function(key) {
    q<-strsplit(key,"|",fixed=TRUE)[[1]]
    cbind(data.frame(dataset=d$dataset,repeat_id=r,method=q[1],rule=q[2]),
          as.data.frame(as.list(regression_metrics(y,oof[,key]))))
  })
  preds<-do.call(rbind,lapply(keys,function(key) {
    q<-strsplit(key,"|",fixed=TRUE)[[1]]
    data.frame(dataset=d$dataset,repeat_id=r,fold=fold,row_id=seq_len(n),
               method=q[1],rule=q[2],observed=y,prediction=oof[,key])
  }))
  list(metrics=do.call(rbind,rows),preds=preds,details=do.call(rbind,details),
       tuning=do.call(rbind,tune))
}
# Stability ensemble: repeated 80% subsampling without replacement, freshly
# tuned within each subsample. It estimates empirical perturbation stability,
# not classical error-controlled thresholded stability selection.
one_subsample <- function(d,r) {
  X<-d$X;y<-d$y;n<-nrow(X)
  tr<-sort(sample.int(n,floor(CFG$subsample_fraction*n),replace=FALSE))
  # A training row is supplied as Xnew solely to use the common fit routine.
  z<-fit_all_methods(X[tr,,drop=FALSE],y[tr],X[tr[1],,drop=FALSE],
                       context=paste(d$dataset,"subsample",r))
  list(selected=lapply(z$fits,function(f)f$selected),
       importance=lapply(z$fits,function(f)abs(f$beta)*apply(X[tr,,drop=FALSE],2,sd)),
       tuning=do.call(rbind,lapply(z$fits,function(f)
         data.frame(dataset=d$dataset,subsample=r,method=f$method,rule=f$rule,
                    alpha=f$alpha,fraction=f$fraction,lambda=f$lambda,Size=sum(f$selected)))),
       indices=tr)
}
run_real <- function(datasets) {
  descriptions<-list(); evals<-list(); all_preds<-list(); details<-list(); all_cv<-list()
  stability<-list(); matched<-list(); frequency<-list(); subsample_tuning<-list(); subrows<-list(); full_refits<-list()
  for(i in seq_along(datasets)) {
    d<-datasets[[i]]; di<-match(d$dataset,c("Corn","Riboflavin"));message("Real data: ",d$dataset)
    set.seed(seed_for(3,di))
    descriptions[[i]]<-correlation_description(d)
    write_out(descriptions[[i]],"T04_real_data_characteristics")
    # Store the exact analysis inputs as plain CSV if desired by collaborators.
    write_out(data.frame(response=d$y,d$X,check.names=FALSE),paste0("input_",d$dataset),"raw")
    # Use verified original data checksum so resuming cannot mix different versions.
    data_key<-list(source=d$source,md5=DATA_SOURCES$md5[di],
                   glmnet=as.character(packageVersion("glmnet")))
    data_key$quadprog<-as.character(packageVersion("quadprog"))
    results<-lapply(seq_len(CFG$real_R),function(r) {
      path<-file.path(OUT,"checkpoints",sprintf("real_%s_repeat_%03d.rds",d$dataset,r))
      checkpoint(path,list(version=2L,cfg=CFG,data=data_key,r=r),function() {
        set.seed(seed_for(4,di,r));one_real_repeat(d,r,data_key)
      })
    })
    evals[[i]]<-do.call(rbind,lapply(results,function(x)x$metrics))
    write_out(evals[[i]],"real_repeat_metrics","raw")
    all_preds[[i]]<-do.call(rbind,lapply(results,function(x)x$preds))
    details[[i]]<-do.call(rbind,lapply(results,function(x)x$details))
    all_cv[[i]]<-do.call(rbind,lapply(results,function(x)x$tuning))
    subs<-lapply(seq_len(CFG$stability_B),function(r) {
      path<-file.path(OUT,"checkpoints",sprintf("real_%s_stability_%03d.rds",d$dataset,r))
      checkpoint(path,list(version=2L,cfg=CFG,data=data_key,r=r),function() {
        message("  ",d$dataset," stability subsample ",r,"/",CFG$stability_B)
        set.seed(seed_for(6,di,r));one_subsample(d,r)
      })
    })
    subsample_tuning[[i]]<-do.call(rbind,lapply(subs,function(x)x$tuning))
    subrows[[i]]<-do.call(rbind,lapply(seq_along(subs),function(r)
      data.frame(dataset=d$dataset,subsample=r,row_id=subs[[r]]$indices)))
    st<-list(); fr<-list()
    for(key in names(subs[[1]]$selected)) {
      S<-do.call(rbind,lapply(subs,function(x)x$selected[[key]]))
      q<-strsplit(key,"|",fixed=TRUE)[[1]]
      st[[key]]<-data.frame(dataset=d$dataset,method=q[1],rule=q[2],
          B=nrow(S),subsample_fraction=CFG$subsample_fraction,
          MeanSize=mean(rowSums(S)),SDSize=sd(rowSums(S)),
          Jaccard=pairwise_jaccard(S),Nogueira=nogueira(S),
          AllEmpty=mean(rowSums(S)==0),AllFull=mean(rowSums(S)==ncol(S)))
      fr[[key]]<-data.frame(dataset=d$dataset,method=q[1],rule=q[2],
                  feature=colnames(d$X),feature_index=seq_len(ncol(d$X)),
                  selection_frequency=colMeans(S))
    }
    stability[[i]]<-do.call(rbind,st); frequency[[i]]<-do.call(rbind,fr)
    # Fixed-size sensitivity among subsamples where ALL methods selected >= k.
    # Restrict to CV-min; do not pad with zeros or claim unconditional stability.
    matched_rows<-list()
    keys<-paste(METHODS,"CV-min",sep="|")
    for(k in c(3L,5L,10L,20L)) {
      eligible<-which(vapply(subs,function(z)
        all(vapply(z$selected[keys],sum,numeric(1))>=k),logical(1)))
      for(key in keys) {
        J<-NStab<-NA_real_
        if(length(eligible)>=2L) {
          S<-do.call(rbind,lapply(subs[eligible],function(z) {
            idx<-which(z$selected[[key]])
            ids<-idx[order(-z$importance[[key]][idx],idx)][seq_len(k)]
            sel<-rep(FALSE,ncol(d$X));sel[ids]<-TRUE;sel
          }))
          J<-pairwise_jaccard(S);NStab<-nogueira(S)
        }
        matched_rows[[paste(k,key)]]<-data.frame(dataset=d$dataset,
          method=strsplit(key,"|",fixed=TRUE)[[1]][1],rule="CV-min",
          fixed_k=k,eligible_B=length(eligible),total_B=length(subs),
          eligible_fraction=length(eligible)/length(subs),Jaccard=J,Nogueira=NStab)
      }
    }
    matched[[i]]<-do.call(rbind,matched_rows)
    # Descriptive all-data refits, not used in predictive evaluation.
    path<-file.path(OUT,"checkpoints",sprintf("real_%s_descriptive_full_fit.rds",d$dataset))
    refit<-checkpoint(path,list(version=2L,cfg=CFG,data=data_key),function() {
      message("  ",d$dataset," descriptive fit")
      set.seed(seed_for(7,di));fit_all_methods(d$X,d$y,d$X[1,,drop=FALSE],
          context=paste(d$dataset,"descriptive fit"))$fits
    })
    full_refits[[i]]<-do.call(rbind,lapply(refit,function(z) {
      data.frame(dataset=d$dataset,method=z$method,rule=z$rule,
        feature=colnames(d$X),coefficient=z$beta,
        standardized_X_coefficient=z$beta*apply(d$X,2,sd),
        selected=z$selected,intercept=z$intercept,
        alpha=z$alpha,lambda=z$lambda)
    }))
    # Selection frequencies: common union of top features per method so the
    # display does not privilege one estimator. Full frequencies are in CSV.
    freq<-subset(frequency[[i]],rule=="CV-min")
    if(d$dataset=="Corn") {
      draw_figure("F06_corn_selection_frequency",function() {
        plot(range(d$wavelength),c(0,1),type="n",xlab="Wavelength (nm)",ylab="Selection frequency")
        for(m in METHODS) {
          q<-freq[freq$method==m,]; q<-q[order(q$feature_index),]
          lines(d$wavelength[q$feature_index],q$selection_frequency,col=COLS[m],lwd=1.5)
        }
        legend("topright",METHODS,col=COLS,lwd=2,bty="n",cex=.75)
      })
    } else {
      top<-unique(unlist(lapply(METHODS,function(m) {
        q<-freq[freq$method==m & freq$selection_frequency>0,]
        head(q$feature[order(-q$selection_frequency,q$feature)],10)
      })))
      if(length(top)==0) top<-head(colnames(d$X),1)
      mx<-sapply(top,function(g)max(freq$selection_frequency[freq$feature==g]))
      top<-head(top[order(-mx,top)],25)
      A<-sapply(METHODS,function(m) {
        q<-freq[freq$method==m,];q$selection_frequency[match(top,q$feature)]
      })
      if(is.null(dim(A))) A<-matrix(A,nrow=length(top),ncol=length(METHODS))
      rownames(A)<-top;colnames(A)<-METHODS
      draw_figure("F08_riboflavin_selection_frequency",function() {
        par(mar=c(4,10,2,1))
        barplot(t(A[nrow(A):1,,drop=FALSE]),beside=TRUE,horiz=TRUE,
             col=COLS,names.arg=rev(top),las=1,cex.names=.6,xlim=c(0,1),
             xlab="Selection frequency")
        legend("bottomright",METHODS,fill=COLS,bty="n",cex=.7)
      },width=8,height=max(5,length(top)*.32))
    }
  }
  dsc<-do.call(rbind,descriptions);raw<-do.call(rbind,evals)
  pr<-do.call(rbind,all_preds);det<-do.call(rbind,details);tune<-do.call(rbind,all_cv)
  st<-do.call(rbind,stability);fq<-do.call(rbind,frequency)
  perf<-summarize_by(raw,c("dataset","method","rule"),c("RMSE","MAE","MSE","R2"),mc=FALSE)
  sizes<-summarize_by(det,c("dataset","method","rule"),"selected",mc=FALSE)
  perf<-merge(perf,sizes[,c("dataset","method","rule","selected_mean","selected_sd")],
              by=c("dataset","method","rule"),sort=FALSE)
  # Pre-specified check for tuning-grid boundary concentration.
  tuning_sets<-list(outer=det,subsample=do.call(rbind,subsample_tuning))
  boundary<-do.call(rbind,lapply(names(tuning_sets),function(stage) {
    z<-tuning_sets[[stage]]
    do.call(rbind,lapply(split(z,list(z$dataset,z$method,z$rule),drop=TRUE),function(q) {
      is_en<-grepl("Elastic Net",q$method[1],fixed=TRUE)
      data.frame(dataset=q$dataset[1],stage=stage,method=q$method[1],rule=q$rule[1],
        N=nrow(q),lambda_lower=min(CFG$fractions),
        fraction_at_lambda_lower=mean(abs(q$fraction-min(CFG$fractions))<1e-12),
        fraction_at_lambda_upper=mean(abs(q$fraction-max(CFG$fractions))<1e-12),
        fraction_at_alpha_lower=if(is_en) mean(q$alpha==min(CFG$alphas)) else NA_real_,
        fraction_at_alpha_upper=if(is_en) mean(q$alpha==max(CFG$alphas)) else NA_real_)
    }))
  }))
  write_out(boundary,"S08_real_tuning_boundaries")
  if(any(boundary$rule=="CV-min" & boundary$fraction_at_lambda_lower>=.20))
    warning("At least 20% of CV-min choices hit the smallest lambda fraction; review S08 before interpretation.")
  write_out(do.call(rbind,matched),"S09_real_size_matched_stability")
  write_out(dsc,"T04_real_data_characteristics")
  write_out(subset(perf,rule=="CV-min"),"T05_real_prediction_main")
  write_out(subset(st,rule=="CV-min"),"T06_real_stability_main")
  write_out(subset(perf,rule=="Sparse-1SE"),"S04_real_prediction_sparse")
  write_out(subset(st,rule=="Sparse-1SE"),"S05_real_stability_sparse")
  write_out(raw,"real_repeat_metrics","raw");write_out(pr,"real_OOF_predictions","raw")
  write_out(det,"real_outer_fold_tuning","raw");write_out(tune,"real_inner_cv_scores","raw")
  write_out(do.call(rbind,subsample_tuning),"real_subsample_tuning","raw")
  write_out(do.call(rbind,subrows),"real_subsample_indices","raw")
  write_out(fq,"real_selection_frequencies","raw")
  # Standardized-X coefficient column expresses change in response units per
  # sample SD of predictor; it does not standardize the response.
  refits<-do.call(rbind,full_refits)
  refits<-merge(refits,fq,by=c("dataset","method","rule","feature"),sort=FALSE)
  write_out(refits,"real_descriptive_full_data_coefficients","raw")
  # Paired repeat-wise differences, descriptive only (overlapping CV repeats).
  pairs<-list()
  for(rule in RULES) for(method in setdiff(METHODS,"Lasso")) {
    a<-raw[raw$rule==rule & raw$method==method,]
    b<-raw[raw$rule==rule & raw$method=="Lasso",]
    dd<-merge(a,b,by=c("dataset","repeat_id"),suffixes=c(".method",".lasso"))
    pairs[[paste(rule,method)]]<-data.frame(dataset=dd$dataset,repeat_id=dd$repeat_id,
       method=method,rule=rule,RMSE=dd$RMSE.method-dd$RMSE.lasso,
       MAE=dd$MAE.method-dd$MAE.lasso,R2=dd$R2.method-dd$R2.lasso)
  }
  write_out(summarize_by(do.call(rbind,pairs),c("dataset","method","rule"),
                         c("RMSE","MAE","R2"),mc=FALSE),"S06_real_paired_differences")
  draw_figure("SFig02_real_prediction_stability",function() {
    par(mfrow=c(1,length(datasets)),mar=c(4,4,2,1))
    z<-merge(subset(perf,rule=="CV-min"),subset(st,rule=="CV-min"),
             by=c("dataset","method","rule"))
    for(ds in unique(z$dataset)) {
      a<-z[z$dataset==ds,]; plot(a$RMSE_mean,a$Jaccard,col=COLS[a$method],pch=16,
         ylim=c(0,1),xlab="Mean repeated-CV RMSE",ylab="Subsample Jaccard",main=ds)
      legend("bottomright",METHODS,col=COLS,pch=16,bty="n",cex=.6)
    }
  },width=9,height=4)
  invisible(list(performance=perf,stability=st,frequency=fq))
}


# ---- 6. Execute requested stages ------------------------------------------
if("theory" %in% STAGES) run_stage("theory", {
  message("Running Simulation I (theory)...")
  run_theory()
  run_embedding()
  stopifnot(nrow(read.csv(file.path(ROOT,"tables","T02_theory_exact_vs_MC.csv")))==360L,
            nrow(read.csv(file.path(ROOT,"tables","S01_asymptotic_regimes.csv")))==72L,
            nrow(read.csv(file.path(ROOT,"tables","S07_structured_high_dimensional_embedding.csv")))==18L)
})
if("simulation" %in% STAGES) run_stage("simulation", {
  message("Running Simulation II...")
  check_weighted_kkt()
  run_simulation()
  n_scenarios <- nrow(simulation_grid())
  stopifnot(n_scenarios==17L,
    nrow(read.csv(file.path(ROOT,"tables","T03_high_dimensional_main.csv")))==n_scenarios*length(METHODS),
    nrow(read.csv(file.path(ROOT,"tables","S02_high_dimensional_sparse_sensitivity.csv")))==n_scenarios*length(METHODS),
    nrow(read.csv(file.path(ROOT,"raw","simulation_replicate_metrics.csv")))==
      n_scenarios*CFG$sim_R*length(METHODS)*length(RULES))
})
if("real" %in% STAGES) run_stage("real", {
datasets<-load_datasets()
status_path<-file.path(ROOT,"metadata","real_study_status.csv")
# Each dataset uses the same pre-specified alpha grid, with lower lambda
# bounds chosen before the final runs based on the original pilot diagnostics.
base_cfg<-CFG
dataset_solver_versions<-c(Corn="final-v1-corn-dual",Riboflavin="final-v1-ribo-certified")
write.csv(data.frame(dataset=names(dataset_solver_versions),
                     solver_version=unname(dataset_solver_versions)),
          file.path(ROOT,"metadata","solver_versions.csv"),row.names=FALSE)
for(ds in requested_datasets) {
  CFG<-base_cfg
  CFG$solver_version<-unname(dataset_solver_versions[ds])
  CFG$inner_K<-5L
  CFG$fractions<-exp(seq(log(1),log(if(ds=="Corn") .0001 else .001),length.out=40L))
  CFG$alphas<-c(.1,.3,.5,.7,.9,.99)
  OUT<-file.path(ROOT,ds)
  for(d in c("tables","figures","raw","checkpoints","metadata"))
    dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
  capture.output(CFG,file=file.path(OUT,"metadata","configuration.txt"))
  marker<-file.path(OUT,"metadata","COMPLETE.txt")
  if(file.exists(marker)) unlink(marker)
  result<-tryCatch({
    message("\n===== START ",ds," =====")
    check_weighted_kkt()
    if(ds=="Corn") {
      # Check both dual implementations on a deterministic correlated toy design.
      set.seed(seed_for(10))
      shared<-rnorm(30); Xtest<-matrix(shared,30,12)+matrix(rnorm(360,sd=.02),30,12)
      ytest<-shared+rnorm(30,sd=.15)
      pp<-prepare_training(Xtest,ytest); ww<-ridge_weights(pp)
      invisible(fit_path(pp,ww,1,c(1,.3,.03),context="Corn dual Lasso self-check"))
      invisible(fit_path(pp,ww,.3,c(1,.3,.03),context="Corn dual EN self-check"))
    }
    run_real(datasets[ds])
    # Structural checks: each dataset has four methods x two tuning rules.
    ptab<-read.csv(file.path(OUT,"tables","T05_real_prediction_main.csv"))
    stab<-read.csv(file.path(OUT,"tables","T06_real_stability_main.csv"))
    preds<-read.csv(file.path(OUT,"raw","real_OOF_predictions.csv"))
    stopifnot(nrow(ptab)==4L,nrow(stab)==4L,
              all(ptab$N==CFG$real_R),all(stab$B==CFG$stability_B),
              nrow(preds)==nrow(datasets[[ds]]$X)*CFG$real_R*length(METHODS)*length(RULES),
              all(is.finite(preds$prediction)), !anyDuplicated(preds[c("repeat_id","row_id","method","rule")]))
    writeLines(c(paste("Completed:",format(Sys.time())),paste("Solver:",CFG$solver_version)),
               marker)
    if(file.exists(file.path(OUT,"metadata","ERROR.txt"))) unlink(file.path(OUT,"metadata","ERROR.txt"))
    message("===== COMPLETE ",ds," =====")
    list(status="complete",error="")
  },error=function(e) {
    msg<-conditionMessage(e)
    writeLines(c(format(Sys.time()),msg),file.path(OUT,"metadata","ERROR.txt"))
    message("===== FAILED ",ds,": ",msg," =====")
    list(status="failed",error=msg)
  })
  capture.output(sessionInfo(),file=file.path(OUT,"metadata","session_info.txt"))
  old<-if(file.exists(status_path)) read.csv(status_path,stringsAsFactors=FALSE) else
    data.frame(dataset=character(),status=character(),error=character(),stringsAsFactors=FALSE)
  old<-old[old$dataset!=ds,,drop=FALSE]
  row<-data.frame(dataset=ds,status=result$status,error=result$error,stringsAsFactors=FALSE)
  write.csv(rbind(old,row),status_path,row.names=FALSE)
}
OUT<-ROOT
CFG<-base_cfg
completed<-c("Corn","Riboflavin")[file.exists(file.path(ROOT,c("Corn","Riboflavin"),"metadata","COMPLETE.txt"))]
# Combine only validated completed datasets; a one-dataset result is clearly
# labeled partial and does not masquerade as the complete two-dataset output.
tables<-c("T04_real_data_characteristics","T05_real_prediction_main",
          "T06_real_stability_main","S04_real_prediction_sparse","S05_real_stability_sparse",
          "S06_real_paired_differences","S08_real_tuning_boundaries",
          "S09_real_size_matched_stability")
for(tab in tables) {
  combined<-file.path(ROOT,"tables",paste0(tab,".csv"))
  partial<-file.path(ROOT,"tables",paste0(tab,"_PARTIAL.csv"))
  if(length(completed)>0) {
    dat<-do.call(rbind,lapply(completed,function(ds)
       read.csv(file.path(ROOT,ds,"tables",paste0(tab,".csv")),check.names=FALSE)))
    if(length(completed)==2L) {
      write.csv(dat,combined,row.names=FALSE,na="")
      if(file.exists(partial)) unlink(partial)
    } else {
      write.csv(dat,partial,row.names=FALSE,na="")
      if(file.exists(combined)) unlink(combined)
    }
  } else {
    if(file.exists(combined)) unlink(combined)
    if(file.exists(partial)) unlink(partial)
  }
}
capture.output(sessionInfo(),file=file.path(ROOT,"metadata","session_info.txt"))
message("Completed datasets: ",paste(completed,collapse=", "))
message("Output folder: ",normalizePath(ROOT))
# Display the actual dataset-specific error instead of only a generic failure.
if(!all(requested_datasets %in% completed)) {
  failed<-setdiff(requested_datasets,completed)
  status<-read.csv(status_path,stringsAsFactors=FALSE)
  print(status,row.names=FALSE)
  rows<-status[status$dataset %in% failed,,drop=FALSE]
  detail<-if(nrow(rows)) paste(paste0(rows$dataset,": ",rows$error),collapse="; ") else
    paste(failed,collapse=", ")
  stop("Real-data study incomplete. ",detail,
       ". See ",status_path,call.=FALSE)
}
if(length(completed)==2L) {
  message("BOTH REAL-DATA ANALYSES COMPLETED SUCCESSFULLY.")
} else {
  message("Requested dataset completed. Run the other dataset to complete the study.")
}

})
OUT<-ROOT
capture.output(sessionInfo(),file=file.path(ROOT,"metadata","session_info.txt"))
packages<-c("glmnet","quadprog")
write_out(data.frame(package=packages,version=vapply(packages,function(p)
   if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else NA_character_,
   character(1))),"package_versions","metadata")
message("Finished requested stages. Review output in: ",normalizePath(ROOT))

if(file.exists(stage_status_path)) {
  status <- read.csv(stage_status_path,stringsAsFactors=FALSE)
  print(status,row.names=FALSE)
  needed <- c("theory","simulation","real")
  if(all(needed %in% status$stage[status$status=="complete"]))
    message("ALL FULL-STUDY STAGES COMPLETED SUCCESSFULLY.")
  else message("Full study not yet marked complete. See ",stage_status_path)
}
