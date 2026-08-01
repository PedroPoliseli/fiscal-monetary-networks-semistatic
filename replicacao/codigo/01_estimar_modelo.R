# =============================================================================
# RAMSEY SOCIAL E FISCAL LIDER COM MANDATO WITHIN + ACROSS
# Calibracao completa de Rubbo; benchmark de impacto comparavel aos exercicios
# anteriores. Ramsey minimiza welfare completo. Nos targets estritos, o fiscal
# minimiza somente within + across.
# =============================================================================

required <- c("Matrix", "osqp", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Pacotes ausentes: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({library(Matrix); library(osqp); library(ggplot2)})
options(stringsAsFactors = FALSE, scipen = 999)

script_directory <- function() {
  a <- commandArgs(trailingOnly = FALSE); f <- grep("^--file=", a, value = TRUE)
  if (!length(f)) return(normalizePath(getwd()))
  normalizePath(dirname(sub("^--file=", "", f[[1L]])))
}
max_abs <- function(x) if (!length(x)) 0 else max(abs(as.numeric(x)))
quad_cols <- function(X, Q) vapply(seq_len(ncol(X)), function(j) as.numeric(crossprod(X[,j], Q %*% X[,j])), numeric(1))

package_root <- Sys.getenv("FISCAL_PACKAGE_ROOT", unset = "")
BASE_DIR <- if (nzchar(package_root)) file.path(normalizePath(package_root), "codigo") else script_directory()
env_num <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) return(default)
  parsed <- suppressWarnings(as.numeric(value))
  if (!is.finite(parsed)) stop("Valor invalido em ", name, ": ", value)
  parsed
}
env_int <- function(name, default) as.integer(round(env_num(name, default)))

RESULT_NAME <- Sys.getenv("FISCAL_RESULT_NAME", unset = "resultados_ramsey_vs_fiscal_mandato_within_across")
RESULT_DIR <- file.path(dirname(BASE_DIR), "resultados", RESULT_NAME)
dir.create(RESULT_DIR, recursive = TRUE, showWarnings = FALSE)
d <- readRDS(file.path(dirname(BASE_DIR), "dados", "entrada", "rubbo_calibracao_2012.rds"))

CFG <- list(T=env_int("FISCAL_T", 60L), plot_T=env_int("FISCAL_PLOT_T", 20L),
            rho=.9975, rho_a=env_num("FISCAL_RHO_A", .8), shock=env_num("FISCAL_SHOCK", -10),
            gamma=1, varphi=2, G_share=env_num("FISCAL_G_SHARE", .05), G_bar=NA_real_,
            tau_max=.99, epsilon=8,
            tol=env_num("FISCAL_TOL",1e-8), ridge=1e-10, active_shock_tol=1e-12)
if (CFG$T < 1L) stop("FISCAL_T deve ser positivo.")
CFG$plot_T <- min(CFG$plot_T, CFG$T)
if (CFG$G_share <= 0 || CFG$G_share >= 1) stop("FISCAL_G_SHARE deve estar em (0,1).")
if (CFG$rho_a < 0 || CFG$rho_a >= 1) stop("FISCAL_RHO_A deve estar no intervalo [0,1).")

sectors <- d$sectors
alpha <- drop(d$augmented_model$alpha)
beta <- drop(d$augmented_model$beta)
Omega <- d$augmented_model$Omega
Delta <- d$augmented_model$Delta
lambda <- drop(d$augmented_model$lambda)
b <- drop(d$augmented_model$b)
v <- d$augmented_model$v
Csi <- (d$welfare$Csi + t(d$welfare$Csi))/2
Csi1 <- (d$welfare$Csi1 + t(d$welfare$Csi1))/2
Csi2 <- (d$welfare$Csi2 + t(d$welfare$Csi2))/2
N <- length(alpha); G <- N-1L; goods <- 2:N; nT_full <- CFG$T+1L
oil_g <- match("211000", sectors$codigo_setor); oil <- oil_g+1L
oil_name <- sectors$descricao_setor[oil_g]
w_gap <- CFG$gamma + CFG$varphi

# Verificacao de que as matrizes do nosso modelo coincidem com b e v de Rubbo.
S <- diag(N)-Delta%*%Omega-Delta%*%tcrossprod(alpha,beta)
M <- solve(S); Gamma <- M%*%Delta; B <- drop(Gamma%*%alpha)
Gamma_a <- tcrossprod(B,lambda)-Gamma
transport_error <- c(b=max_abs(w_gap*B-b), v=max_abs(Gamma_a-v))

delta <- diag(Delta)
dc_raw <- lambda*(1-delta)/delta; D_DC <- sum(dc_raw); phi <- dc_raw/D_DC
bar_tau <- rep(1/CFG$epsilon,G)
# As equacoes linearizadas de Rubbo usam pontos percentuais. Logo, x tambem
# entra na Phillips curve em pontos percentuais, enquanto o wedge e o gasto
# fiscal usam x/100 em unidades logaritmicas.
xmax <- 100 * -log((1-CFG$tau_max)/(1-bar_tau))
kappa_fiscal <- (1-bar_tau)*lambda[goods]

a_full <- matrix(0,N,nT_full); a_full[oil,] <- CFG$shock*CFG$rho_a^(0:CFG$T)
yn_full <- drop(crossprod(lambda,a_full))
disc_full <- CFG$rho^(0:CFG$T)
# G_share e a fracao do produto de estado estacionario em valor presente no
# horizonte numerico. A normalizacao usada aqui e Y_bar=1 por periodo.
CFG$G_bar <- CFG$G_share * sum(disc_full)
# Nesta versao sem estados ou expectativas, a cauda abaixo do limiar nao afeta
# periodos anteriores. Ela e exportada como zero para evitar fatorar blocos inuteis.
active_cols <- which(abs(a_full[oil,]) >= CFG$active_shock_tol)
active_last <- if (length(active_cols)) max(active_cols) else 1L
nT <- active_last
a <- a_full[,seq_len(nT),drop=FALSE]
yn <- yn_full[seq_len(nT)]
disc <- disc_full[seq_len(nT)]

# pi_t = K*[y_t;x_t] + e_t, com K=[b,-Gamma_g] e e_t=v*A_t.
K <- cbind(b,-Gamma[,goods,drop=FALSE])
e <- v%*%a
# Ramsey: welfare completo. Demais regimes: mandato fiscal within + across,
# com pesos institucionais iguais e sem penalidade direta do hiato.
# Pesos institucionais iguais: 1/2 para within e 1/2 para across.
Csi_WA <- (Csi1 + Csi2)/2
Qcontrol_social <- crossprod(K,Csi%*%K)
Qcontrol_social[1,1] <- Qcontrol_social[1,1]+w_gap
Qcontrol_social <- (Qcontrol_social+t(Qcontrol_social))/2
Qcontrol_social[-1,-1] <- Qcontrol_social[-1,-1] + diag(CFG$ridge,G)
Qcontrol_WA <- crossprod(K,Csi_WA%*%K)
Qcontrol_WA <- (Qcontrol_WA+t(Qcontrol_WA))/2
Qcontrol_WA[-1,-1] <- Qcontrol_WA[-1,-1] + diag(CFG$ridge,G)

build_qp <- function(target) {
  social_objective <- identical(target, "Ramsey")
  Qcontrol <- if (social_objective) Qcontrol_social else Qcontrol_WA
  Csi_objective <- if (social_objective) Csi else Csi_WA
  if (target=="CPI") {
    # Elimina y_t usando beta'pi_t=0. Isso impoe o target exatamente e evita
    # manter uma igualdade numericamente mal condicionada em cada periodo.
    cpi_coeff <- drop(crossprod(beta,K))
    cpi_y <- cpi_coeff[1]
    if (abs(cpi_y)<1e-10) stop("Coeficiente do hiato no CPI target e numericamente nulo.")
    cpi_ax <- -cpi_coeff[-1]/cpi_y
    cpi_a0 <- -drop(crossprod(beta,e))/cpi_y
    R_cpi <- rbind(cpi_ax,diag(G))
    Q_cpi <- crossprod(R_cpi,Qcontrol%*%R_cpi)
    Q_cpi <- (Q_cpi+t(Q_cpi))/2
    nv <- G*nT; idx_x <- seq_len(nv)
    P <- bdiag(lapply(disc,function(w) 100*w*Matrix(Q_cpi,sparse=TRUE)))
    q <- unlist(lapply(seq_len(nT),function(t) {
      h <- c(cpi_a0[t],rep(0,G))
      100*disc[t]*drop(crossprod(R_cpi,Qcontrol%*%h+drop(crossprod(K,Csi_objective%*%e[,t]))))
    }),use.names=FALSE)
    budget_scale <- if (CFG$G_bar > 0) 1/CFG$G_bar else 1
    bw <- budget_scale*unlist(lapply(disc,function(w) w*kappa_fiscal/100),use.names=FALSE)
    A_budget <- sparseMatrix(i=rep(1L,length(idx_x)),j=idx_x,x=bw,dims=c(1,nv))
    A_bounds <- sparseMatrix(i=seq_along(idx_x),j=idx_x,x=1,dims=c(length(idx_x),nv))
    A <- rbind(A_budget,A_bounds)
    l <- c(-Inf,rep(0,length(idx_x)))
    u <- c(budget_scale*CFG$G_bar,rep(xmax,nT))
    return(list(P=forceSymmetric(P,uplo="U"),q=q,A=A,l=l,u=u,
                idx_y=integer(0),idx_x=idx_x,target_rows=integer(0),
                reduced_cpi=TRUE,cpi_a0=cpi_a0,cpi_ax=cpi_ax))
  }
  # Ordem por periodo: [y_t,x_1t,...,x_Gt].
  nc <- G+1L; nv <- nc*nT
  P <- bdiag(lapply(disc,function(w) 100*w*Matrix(Qcontrol,sparse=TRUE)))
  q <- unlist(lapply(seq_len(nT),function(t) 100*disc[t]*drop(crossprod(K,Csi_objective%*%e[,t]))),use.names=FALSE)
  idx_block <- matrix(seq_len(nv),nrow=nc,ncol=nT)
  idx_y <- idx_block[1,]; idx_x <- as.vector(idx_block[-1,,drop=FALSE])

  # Budget PV.
  budget_scale <- if (CFG$G_bar > 0) 1/CFG$G_bar else 1
  bw <- budget_scale*unlist(lapply(disc,function(w) w*kappa_fiscal/100),use.names=FALSE)
  A_budget <- sparseMatrix(i=rep(1L,length(idx_x)),j=idx_x,x=bw,dims=c(1,nv))
  # Bounds do instrumento.
  A_bounds <- sparseMatrix(i=seq_along(idx_x),j=idx_x,x=1,dims=c(length(idx_x),nv))
  A <- rbind(A_budget,A_bounds)
  l <- c(-Inf,rep(0,length(idx_x)))
  u <- c(budget_scale*CFG$G_bar,rep(xmax,nT))

  if (target != "Ramsey") {
    rows <- vector("list",nT); rhs <- numeric(nT)
    for (t in seq_len(nT)) {
      target_weights <- if (target=="CPI") beta else phi
      coeff <- drop(crossprod(target_weights,K))
      const <- sum(target_weights*e[,t])
      if (target %in% c("ADC-SS","ADC-Natural")) coeff[-1] <- coeff[-1]+lambda[goods]/D_DC
      rows[[t]] <- sparseMatrix(i=rep(1L,nc),j=idx_block[,t],x=coeff,dims=c(1,nv))
      desired <- if (target=="ADC-SS") -(w_gap/D_DC)*yn[t] else 0
      rhs[t] <- desired-const
    }
    At <- do.call(rbind,rows)
    A <- rbind(A,At); l <- c(l,rhs); u <- c(u,rhs)
    target_rows <- (nrow(A)-nT+1L):nrow(A)
  } else target_rows <- integer(0)
  list(P=forceSymmetric(P,uplo="U"),q=q,A=A,l=l,u=u,
       idx_y=idx_y,idx_x=idx_x,idx_block=idx_block,target_rows=target_rows)
}

solve_policy <- function(target,label) {
  qp <- build_qp(target)
  message("Resolvendo ",label,"...")
  pars <- osqpSettings(eps_abs=CFG$tol,eps_rel=CFG$tol,max_iter=500000L,
                       polishing=TRUE,scaled_termination=TRUE,
                       adaptive_rho=1L,check_termination=25L,verbose=FALSE)
  model <- osqp(P=qp$P,q=qp$q,A=qp$A,l=qp$l,u=qp$u,pars=pars)
  warm_dir <- Sys.getenv("FISCAL_WARM_DIR",unset="")
  if (nzchar(warm_dir)) {
    warm_irf_file <- file.path(warm_dir,"irfs_agregadas.csv")
    warm_x_file <- file.path(warm_dir,"politica_fiscal_setor_tempo.csv")
    if (file.exists(warm_irf_file) && file.exists(warm_x_file)) {
      warm_label <- label
      warm_irf <- read.csv(warm_irf_file,check.names=FALSE)
      if (!warm_label %in% warm_irf$regime && label=="CPI estrito") warm_label <- "DC estrito"
      wy <- warm_irf[warm_irf$regime==warm_label & warm_irf$t < nT,c("t","output_gap")]
      wx <- read.csv(warm_x_file,check.names=FALSE)
      wx <- wx[wx$regime==warm_label & wx$t < nT,c("t","sector_code","x")]
      wx <- wx[order(wx$t,match(wx$sector_code,sectors$codigo_setor)),]
      wy <- wy[order(wy$t),]
      if (nrow(wy)==nT && nrow(wx)==G*nT) {
        xwarm <- matrix(wx$x,nrow=G,ncol=nT)
        zwarm <- if (isTRUE(qp$reduced_cpi)) as.vector(xwarm) else as.vector(rbind(wy$output_gap,xwarm))
        model@WarmStart(x=zwarm)
        message("  warm start: ",warm_label)
      }
    }
  }
  if (exists(".sweep_warm",envir=.GlobalEnv,inherits=FALSE) &&
      exists(label,envir=.sweep_warm,inherits=FALSE)) {
    warm_z <- get(label,envir=.sweep_warm,inherits=FALSE)
    if (length(warm_z)==length(qp$q)) model@WarmStart(x=warm_z)
  }
  tm <- system.time(res <- model@Solve())
  if(!grepl("solved",tolower(res$info$status))) stop(label,": ",res$info$status)
  z <- as.numeric(res$x)
  if (exists(".sweep_warm",envir=.GlobalEnv,inherits=FALSE)) {
    assign(label,z,envir=.sweep_warm)
  }
  x <- matrix(z[qp$idx_x],nrow=G,ncol=nT)
  y <- if (isTRUE(qp$reduced_cpi)) qp$cpi_a0+drop(crossprod(qp$cpi_ax,x)) else z[qp$idx_y]
  pi <- matrix(0,N,nT)
  for(t in seq_len(nT)) pi[,t] <- K%*%c(y[t],x[,t])+e[,t]
  dc <- drop(crossprod(phi,pi))
  adc <- dc+drop(crossprod(lambda[goods]/D_DC,x))
  tau_disc <- (1-bar_tau)*(1-exp(-x/100))
  tau_total <- bar_tau+tau_disc
  spend <- kappa_fiscal*x/100
  loss_gap <- 50*w_gap*y^2
  loss_within <- 50*quad_cols(pi,Csi1)
  loss_across <- 50*quad_cols(pi,Csi2)
  loss_wa <- loss_within + loss_across
  loss_wa_mandate <- 0.5*loss_within + 0.5*loss_across
  loss_social <- loss_gap + loss_wa
  objective_name <- if (target=="Ramsey") "welfare completo" else "0.5 within + 0.5 across"
  objective_period <- if (target=="Ramsey") loss_social else loss_wa_mandate
  Az <- drop(qp$A%*%z)
  violation <- max(c(ifelse(is.finite(qp$l),pmax(qp$l-Az,0),0),ifelse(is.finite(qp$u),pmax(Az-qp$u,0),0)))
  target_res <- if(length(qp$target_rows)) max_abs(Az[qp$target_rows]-qp$l[qp$target_rows]) else NA_real_
  if (target=="CPI") target_res <- max_abs(crossprod(beta,pi))
  spending <- sum(disc*colSums(spend))
  list(label=label,target=target,y=y,x=x,pi=pi,dc=dc,adc=adc,
       tau_disc=tau_disc,tau_total=tau_total,spend=spend,
       loss_t=data.frame(t=0:(nT-1L),gap=loss_gap,within=loss_within,across=loss_across,
                         within_across=loss_wa,total=loss_social,
                         fiscal_objective=objective_period),
       summary=data.frame(regime=label,objetivo_fiscal=objective_name,
                          fiscal_objective_loss=sum(disc*objective_period),
                          within_across_loss=sum(disc*loss_wa),
                          welfare=sum(disc*loss_social),
                          loss_gap=sum(disc*loss_gap),loss_within=sum(disc*loss_within),loss_across=sum(disc*loss_across),
                          fiscal_spending_pv=spending,budget_slack=CFG$G_bar-spending,
                          max_x=max(x),max_tau_disc=max(tau_disc),max_tau_total=max(tau_total),
                          target_residual=target_res,primal_residual=violation,
                          iterations=res$info$iter,elapsed_seconds=unname(tm[["elapsed"]]),status=res$info$status))
}

# Modo compacto para construir uma curva de capacidades fiscais sem exportar
# os grandes paineis setor-periodo em cada ponto. As parcelas sao informadas
# como fracoes do produto de SS em valor presente (por exemplo, 0.0005=0.05%).
sweep_raw <- Sys.getenv("FISCAL_SWEEP_SHARES", unset="")
if (nzchar(sweep_raw)) {
  sweep_shares <- as.numeric(strsplit(sweep_raw, ",", fixed=TRUE)[[1L]])
  if (any(!is.finite(sweep_shares)) || any(sweep_shares < 0) || any(sweep_shares >= 1)) {
    stop("FISCAL_SWEEP_SHARES deve conter fracoes no intervalo [0,1).")
  }
  # Resolver do teto maior para o menor permite warm start eficiente quando a
  # restricao passa gradualmente de folgada para vinculante.
  sweep_shares <- sort(unique(sweep_shares),decreasing=TRUE)
  .sweep_warm <- new.env(parent=emptyenv())
  pv_output <- sum(disc_full)
  regimes_sweep <- list(
    "Ramsey fiscal"="Ramsey",
    "DC estrito"="DC",
    "CPI estrito"="CPI",
    "ADC-SS antigo"="ADC-SS",
    "ADC-Natural"="ADC-Natural"
  )
  sweep_rows <- vector("list", length(sweep_shares)*length(regimes_sweep))
  kk <- 0L
  for (share in sweep_shares) {
    CFG$G_share <- share
    CFG$G_bar <- share*pv_output
    message(sprintf("Curva fiscal: capacidade PV = %.5f%%",100*share))
    for (label in names(regimes_sweep)) {
      sol <- solve_policy(regimes_sweep[[label]],label)
      kk <- kk+1L
      row <- sol$summary
      row$capacity_share <- share
      row$capacity_percent <- 100*share
      row$G_bar <- CFG$G_bar
      row$spending_share <- row$fiscal_spending_pv/pv_output
      row$spending_percent <- 100*row$spending_share
      row$capacity_used_percent <- if (CFG$G_bar > 0) 100*row$fiscal_spending_pv/CFG$G_bar else NA_real_
      sweep_rows[[kk]] <- row
    }
    checkpoint <- do.call(rbind,sweep_rows[seq_len(kk)])
    write.csv(checkpoint,file.path(RESULT_DIR,"curva_capacidade_checkpoint.csv"),row.names=FALSE)
  }
  sweep <- do.call(rbind,sweep_rows)
  append_file <- Sys.getenv("FISCAL_SWEEP_APPEND_FILE",unset="")
  if (nzchar(append_file) && file.exists(append_file)) {
    previous_sweep <- read.csv(append_file,check.names=FALSE)
    if (!all(names(sweep) %in% names(previous_sweep))) {
      stop("A curva informada em FISCAL_SWEEP_APPEND_FILE nao possui todas as colunas necessarias.")
    }
    previous_sweep <- previous_sweep[,names(sweep),drop=FALSE]
    sweep <- rbind(sweep,previous_sweep)
    key <- paste(sweep$regime,format(sweep$capacity_share,digits=16),sep="|")
    sweep <- sweep[!duplicated(key),,drop=FALSE]
  }
  sweep$regime <- factor(sweep$regime,levels=names(regimes_sweep))
  baseline <- sweep[sweep$capacity_share==0,c("regime","welfare","within_across_loss")]
  if (nrow(baseline)) {
    names(baseline)[2:3] <- c("welfare_no_fiscal","within_across_no_fiscal")
    sweep <- merge(sweep,baseline,by="regime",all.x=TRUE,sort=FALSE)
    sweep$welfare_gain_percent <- 100*(sweep$welfare_no_fiscal-sweep$welfare)/sweep$welfare_no_fiscal
    sweep$within_across_gain_percent <- 100*(sweep$within_across_no_fiscal-sweep$within_across_loss)/sweep$within_across_no_fiscal
  } else {
    sweep$welfare_no_fiscal <- NA_real_
    sweep$within_across_no_fiscal <- NA_real_
    sweep$welfare_gain_percent <- NA_real_
    sweep$within_across_gain_percent <- NA_real_
  }
  sweep <- sweep[order(sweep$regime,sweep$capacity_share),]
  write.csv(sweep,file.path(RESULT_DIR,"curva_capacidade_fiscal.csv"),row.names=FALSE)

  decomposition_sweep <- rbind(
    data.frame(sweep[c("regime","capacity_share","capacity_percent")],component="Hiato",value=sweep$loss_gap),
    data.frame(sweep[c("regime","capacity_share","capacity_percent")],component="Within",value=sweep$loss_within),
    data.frame(sweep[c("regime","capacity_share","capacity_percent")],component="Across",value=sweep$loss_across)
  )
  decomposition_sweep$share_welfare_percent <- 100*decomposition_sweep$value/
    rep(sweep$welfare,3L)
  write.csv(decomposition_sweep,file.path(RESULT_DIR,"curva_decomposicao_welfare.csv"),row.names=FALSE)

  if (Sys.getenv("FISCAL_SWEEP_COMPACT",unset="0")=="1") {
    message("Bloco compacto da curva concluido: ",normalizePath(RESULT_DIR))
    quit(save="no",status=0)
  }

  cols_sweep <- c("Ramsey fiscal"="#111111","DC estrito"="#0072B2","CPI estrito"="#CC79A7","ADC-SS antigo"="#D55E00","ADC-Natural"="#009E73")
  theme_sweep <- theme_minimal(base_size=13)+theme(legend.position="bottom",plot.title=element_text(face="bold"))
  p <- ggplot(sweep,aes(capacity_percent,welfare,color=regime))+geom_line(linewidth=1)+geom_point(size=2)+scale_y_log10()+scale_color_manual(values=cols_sweep)+labs(title="Welfare e capacidade fiscal",subtitle="Capacidade como porcentagem do produto de SS em valor presente",x="Capacidade fiscal PV (%)",y="Perda de welfare (escala log)",color=NULL)+theme_sweep
  ggsave(file.path(RESULT_DIR,"curva_welfare_todos_regimes.pdf"),p,width=9,height=6)

  focus <- subset(sweep,regime %in% c("Ramsey fiscal","DC estrito","CPI estrito"))
  p <- ggplot(focus,aes(capacity_percent,welfare,color=regime))+geom_line(linewidth=1.1)+geom_point(size=2.3)+scale_color_manual(values=cols_sweep)+labs(title="Welfare: Ramsey, DC e CPI",subtitle="Detalhe dos regimes com menor perda",x="Capacidade fiscal PV (%)",y="Perda de welfare",color=NULL)+theme_sweep
  ggsave(file.path(RESULT_DIR,"curva_welfare_ramsey_dc_cpi.pdf"),p,width=9,height=6)

  p <- ggplot(sweep,aes(capacity_percent,welfare_gain_percent,color=regime))+geom_hline(yintercept=0,color="grey65")+geom_line(linewidth=1)+geom_point(size=2)+scale_color_manual(values=cols_sweep)+labs(title="Ganho de welfare produzido pela liberdade fiscal",subtitle="Reducao percentual da perda em relacao ao mesmo regime sem fiscal",x="Capacidade fiscal PV (%)",y="Reducao da perda (%)",color=NULL)+theme_sweep
  ggsave(file.path(RESULT_DIR,"curva_ganho_welfare.pdf"),p,width=9,height=6)

  p <- ggplot(sweep,aes(capacity_percent,within_across_loss,color=regime))+geom_line(linewidth=1)+geom_point(size=2)+scale_y_log10()+scale_color_manual(values=cols_sweep)+labs(title="Perda within + across e capacidade fiscal",subtitle="Avaliacao dos componentes diretamente incluidos no novo mandato fiscal",x="Capacidade fiscal PV (%)",y="Within + across (escala log)",color=NULL)+theme_sweep
  ggsave(file.path(RESULT_DIR,"curva_within_across.pdf"),p,width=9,height=6)

  p <- ggplot(sweep,aes(capacity_percent,within_across_gain_percent,color=regime))+geom_hline(yintercept=0,color="grey65")+geom_line(linewidth=1)+geom_point(size=2)+scale_color_manual(values=cols_sweep)+labs(title="Reducao da perda within + across",subtitle="Ganho percentual em relacao ao mesmo regime sem fiscal",x="Capacidade fiscal PV (%)",y="Reducao de within + across (%)",color=NULL)+theme_sweep
  ggsave(file.path(RESULT_DIR,"curva_ganho_within_across.pdf"),p,width=9,height=6)

  p <- ggplot(sweep,aes(capacity_percent,spending_percent,color=regime))+geom_abline(slope=1,intercept=0,linetype=2,color="grey55")+geom_line(linewidth=1)+geom_point(size=2)+scale_color_manual(values=cols_sweep)+labs(title="Capacidade e gasto fiscal efetivamente utilizado",subtitle="A linha tracejada representa utilizacao integral da capacidade",x="Capacidade fiscal PV (%)",y="Gasto fiscal PV (% do produto de SS PV)",color=NULL)+theme_sweep
  ggsave(file.path(RESULT_DIR,"curva_gasto_capacidade.pdf"),p,width=9,height=6)

  decomposition_sweep$regime <- factor(decomposition_sweep$regime,levels=names(regimes_sweep))
  p <- ggplot(decomposition_sweep,aes(capacity_percent,value,color=component))+geom_line(linewidth=.9)+geom_point(size=1.5)+facet_wrap(~regime,scales="free_y")+labs(title="Decomposicao do welfare ao longo da capacidade fiscal",x="Capacidade fiscal PV (%)",y="Perda",color=NULL)+theme_sweep
  ggsave(file.path(RESULT_DIR,"curva_decomposicao_welfare.pdf"),p,width=11,height=8)

  p <- ggplot(decomposition_sweep,aes(capacity_percent,share_welfare_percent,color=component))+geom_line(linewidth=.9)+geom_point(size=1.5)+facet_wrap(~regime)+labs(title="Composicao percentual da perda de welfare",subtitle="Participacao de hiato, within e across na perda total",x="Capacidade fiscal PV (%)",y="Participacao no welfare (%)",color=NULL)+theme_sweep
  ggsave(file.path(RESULT_DIR,"curva_composicao_percentual_welfare.pdf"),p,width=11,height=8)

  writeLines(c(
    "CURVA DE CAPACIDADE FISCAL VERDADEIRA",
    paste0("Choque=",CFG$shock,"%; persistencia=",CFG$rho_a,"; T=",CFG$T),
    paste0("Fator PV do produto de SS=",format(pv_output,digits=12)),
    "Unidades: variaveis de Rubbo e x em pontos percentuais; wedge e gasto usam x/100.",
    "Ramsey minimiza welfare completo. Nos demais regimes, o fiscal minimiza 0,5*within + 0,5*across e o Banco Central zera o target estrito.",
    "Welfare completo e reportado para todos os regimes como criterio social externo.",
    "",capture.output(print(sweep,row.names=FALSE,digits=8))
  ),file.path(RESULT_DIR,"relatorio_curva_capacidade.txt"),useBytes=TRUE)
  message("Curva de capacidade concluida: ",normalizePath(RESULT_DIR))
  quit(save="no",status=0)
}

sols <- list(
  "Ramsey fiscal"=solve_policy("Ramsey","Ramsey fiscal"),
  "DC estrito"=solve_policy("DC","DC estrito"),
  "CPI estrito"=solve_policy("CPI","CPI estrito"),
  "ADC-SS antigo"=solve_policy("ADC-SS","ADC-SS antigo"),
  "ADC-Natural"=solve_policy("ADC-Natural","ADC-Natural")
)

# Completa o horizonte solicitado. A cauda e numericamente nula nesta versao de
# impacto porque nao existe estado de precos relativos nem termo expectacional.
extend_policy <- function(s) {
  add <- nT_full-nT
  if (add <= 0L) return(s)
  s$y <- c(s$y,rep(0,add))
  s$x <- cbind(s$x,matrix(0,G,add))
  s$pi <- cbind(s$pi,matrix(0,N,add))
  s$dc <- c(s$dc,rep(0,add)); s$adc <- c(s$adc,rep(0,add))
  s$tau_disc <- cbind(s$tau_disc,matrix(0,G,add))
  s$tau_total <- cbind(s$tau_total,matrix(rep(bar_tau,add),nrow=G))
  s$spend <- cbind(s$spend,matrix(0,G,add))
  s$loss_t <- rbind(s$loss_t,data.frame(t=nT:CFG$T,gap=0,within=0,across=0,
                                        within_across=0,total=0,fiscal_objective=0))
  s
}
sols <- lapply(sols,extend_policy)
nT_active <- nT
nT <- nT_full; a <- a_full; yn <- yn_full; disc <- disc_full

summary <- do.call(rbind,lapply(sols,`[[`,"summary")); row.names(summary)<-NULL
ramsey_loss <- summary$welfare[summary$regime=="Ramsey fiscal"]
summary$relative_ramsey <- summary$welfare/ramsey_loss
summary$excess_pct_ramsey <- 100*(summary$relative_ramsey-1)
ramsey_wa <- summary$within_across_loss[summary$regime=="Ramsey fiscal"]
summary$relative_within_across_ramsey <- summary$within_across_loss/ramsey_wa

make_irf <- function(s) {
  yn_next <- c(yn[-1],0); gap_next<-c(s$y[-1],0)
  cpi <- drop(crossprod(beta,s$pi)); cpi_next<-c(cpi[-1],0)
  rnat <- CFG$gamma*(yn_next-yn); interest<-rnat+cpi_next+CFG$gamma*(gap_next-s$y)
  data.frame(regime=s$label,t=0:CFG$T,shock=a[oil,],natural_output=yn,output_gap=s$y,
             actual_output=yn+s$y,inflation_cpi=cpi,inflation_dc=s$dc,inflation_adc=s$adc,
             inflation_oil=s$pi[oil,],interest_rate=interest,natural_rate=rnat,
             fiscal_spending_current=colSums(s$spend),
             gap_loss_period=s$loss_t$gap,within_loss_period=s$loss_t$within,
             across_loss_period=s$loss_t$across,
             within_across_loss_period=s$loss_t$within_across,
             welfare_period=s$loss_t$total,
             fiscal_objective_period=s$loss_t$fiscal_objective)
}
irf <- do.call(rbind,lapply(sols,make_irf)); row.names(irf)<-NULL
welfare_time <- do.call(rbind,lapply(sols,function(s) {
  z <- data.frame(regime=s$label,s$loss_t)
  z$discount_factor <- disc
  z$gap_discounted <- disc*z$gap
  z$within_discounted <- disc*z$within
  z$across_discounted <- disc*z$across
  z$within_across_discounted <- disc*z$within_across
  z$total_discounted <- disc*z$total
  z$cumulative_gap <- cumsum(z$gap_discounted)
  z$cumulative_within <- cumsum(z$within_discounted)
  z$cumulative_across <- cumsum(z$across_discounted)
  z$cumulative_within_across <- cumsum(z$within_across_discounted)
  z$cumulative_total <- cumsum(z$total_discounted)
  z
})); row.names(welfare_time)<-NULL

sector_time <- do.call(rbind,lapply(sols,function(s)data.frame(
  regime=s$label,t=rep(0:CFG$T,each=G),sector_code=rep(sectors$codigo_setor,nT),
  sector_name=rep(sectors$descricao_setor,nT),x=as.vector(s$x),
  subsidy_discretionary=as.vector(s$tau_disc),wedge_total=as.vector(s$tau_total),
  fiscal_spending_current=as.vector(s$spend),
  fiscal_spending_pv=as.vector(s$spend*rep(disc,each=G)))))
sector_totals <- aggregate(cbind(fiscal_spending_current,fiscal_spending_pv)~regime+sector_code+sector_name,sector_time,sum)

objective_error <- max(vapply(sols,function(s) {
  expected <- if (s$target=="Ramsey") s$loss_t$total else 0.5*(s$loss_t$within+s$loss_t$across)
  max_abs(s$loss_t$fiscal_objective-expected)
},numeric(1)))
tests <- data.frame(test=c("transport_b","transport_v","targets","budgets","tau_max","Ramsey_dominates","fiscal_objective_definition","CPI_zero","ADC_Natural_y_zero","ADC_SS_actual_zero"),
                    value=c(transport_error["b"],transport_error["v"],max(summary$target_residual,na.rm=TRUE),
                            max(0,max(summary$fiscal_spending_pv-CFG$G_bar)),max(0,max(summary$max_tau_total-CFG$tau_max)),
                            max(0,max(ramsey_loss-summary$welfare)),objective_error,
                            max_abs(crossprod(beta,sols[["CPI estrito"]]$pi)),max_abs(sols[["ADC-Natural"]]$y),
                            max_abs(yn+sols[["ADC-SS antigo"]]$y)),
                    tolerance=c(1e-10,1e-10,1e-6,1e-7,1e-8,1e-6,1e-12,1e-6,1e-6,1e-6))
tests$pass <- tests$value<=tests$tolerance

write.csv(summary,file.path(RESULT_DIR,"resumo_politicas.csv"),row.names=FALSE)
write.csv(irf,file.path(RESULT_DIR,"irfs_agregadas.csv"),row.names=FALSE)
write.csv(welfare_time,file.path(RESULT_DIR,"welfare_decomposicao_periodo.csv"),row.names=FALSE)
write.csv(sector_time,file.path(RESULT_DIR,"politica_fiscal_setor_tempo.csv"),row.names=FALSE)
write.csv(sector_totals,file.path(RESULT_DIR,"politica_fiscal_totais_setoriais.csv"),row.names=FALSE)
write.csv(tests,file.path(RESULT_DIR,"testes_numericos.csv"),row.names=FALSE)
saveRDS(list(config=CFG,summary=summary,irf=irf,welfare_time=welfare_time,
             sector_time=sector_time,sector_totals=sector_totals,tests=tests,
             solutions=sols),
        file.path(RESULT_DIR,"resultados_completos.rds"))

theme_paper <- theme_minimal(base_size=11)+theme(legend.position="bottom",panel.grid.minor=element_blank(),plot.title=element_text(face="bold"),strip.text=element_text(face="bold"))
levels_r <- c("Ramsey fiscal","DC estrito","CPI estrito","ADC-SS antigo","ADC-Natural")
cols <- c("Ramsey fiscal"="#111111","DC estrito"="#0072B2","CPI estrito"="#CC79A7","ADC-SS antigo"="#D55E00","ADC-Natural"="#009E73")
pdat <- irf[irf$t<=CFG$plot_T,]; pdat$regime<-factor(pdat$regime,levels=levels_r)
long <- rbind(data.frame(pdat[c("regime","t")],var="Produto observado",value=pdat$actual_output),
              data.frame(pdat[c("regime","t")],var="Produto natural",value=pdat$natural_output),
              data.frame(pdat[c("regime","t")],var="Hiato",value=pdat$output_gap),
              data.frame(pdat[c("regime","t")],var="Inflacao CPI",value=pdat$inflation_cpi),
              data.frame(pdat[c("regime","t")],var="Inflacao DC",value=pdat$inflation_dc),
              data.frame(pdat[c("regime","t")],var="Juro nominal",value=pdat$interest_rate))
p<-ggplot(long,aes(t,value,color=regime))+geom_hline(yintercept=0,color="grey75",linewidth=.3)+geom_line(linewidth=.75)+facet_wrap(~var,scales="free_y",ncol=2)+scale_color_manual(values=cols)+labs(title="Benchmark fiscal com calibracao completa de Rubbo",subtitle="Sequencia de respostas de impacto; sem expectativas e estado acumulado",x="Trimestres",y="Desvio percentual",color=NULL)+theme_paper
ggsave(file.path(RESULT_DIR,"impulso_resposta_agregado.pdf"),p,width=10,height=8)
long_zoom <- long[long$t<=min(12L,CFG$T),]
p<-ggplot(long_zoom,aes(t,value,color=regime))+geom_hline(yintercept=0,color="grey75",linewidth=.3)+geom_line(linewidth=.8)+facet_wrap(~var,scales="free_y",ncol=2)+scale_color_manual(values=cols)+labs(title="Benchmark fiscal: zoom da resposta inicial",subtitle="Primeiros 12 trimestres",x="Trimestres",y="Desvio percentual",color=NULL)+theme_paper
ggsave(file.path(RESULT_DIR,"impulso_resposta_agregado_zoom.pdf"),p,width=10,height=8)

p<-ggplot(pdat,aes(t,fiscal_spending_current,color=regime))+geom_line(linewidth=.8)+scale_color_manual(values=cols)+labs(title="Gasto fiscal corrente",x="Trimestres",y="Gasto",color=NULL)+theme_paper
ggsave(file.path(RESULT_DIR,"gasto_fiscal_corrente.pdf"),p,width=9,height=6)
p<-ggplot(pdat[pdat$t<=min(12L,CFG$T),],aes(t,fiscal_spending_current,color=regime))+geom_line(linewidth=.8)+scale_color_manual(values=cols)+labs(title="Gasto fiscal corrente: zoom inicial",subtitle="Primeiros 12 trimestres",x="Trimestres",y="Gasto",color=NULL)+theme_paper
ggsave(file.path(RESULT_DIR,"gasto_fiscal_corrente_zoom.pdf"),p,width=9,height=6)

agg_all<-aggregate(fiscal_spending_pv~sector_code+sector_name,sector_totals,sum)
agg_positive<-agg_all[agg_all$fiscal_spending_pv>1e-12,]
top_codes<-head(agg_positive$sector_code[order(-agg_positive$fiscal_spending_pv)],20)
top<-sector_totals[sector_totals$sector_code%in%top_codes,]; top$short<-substr(top$sector_name,1,43); top$regime<-factor(top$regime,levels=levels_r)
p<-ggplot(top,aes(fiscal_spending_pv,reorder(short,fiscal_spending_pv),color=regime))+geom_point(size=2)+scale_color_manual(values=cols)+labs(title="Gasto fiscal setorial em valor presente",subtitle="Setores com gasto positivo em pelo menos um regime",x="Gasto PV",y=NULL,color=NULL)+theme_paper
ggsave(file.path(RESULT_DIR,"gasto_setorial_valor_presente.pdf"),p,width=11,height=8)

heat<-sector_time[sector_time$sector_code%in%top_codes & sector_time$t<=CFG$plot_T,]; heat$short<-substr(heat$sector_name,1,37); heat$regime<-factor(heat$regime,levels=levels_r)
p<-ggplot(heat,aes(t,short,fill=fiscal_spending_current))+geom_tile()+facet_wrap(~regime,ncol=2)+scale_fill_gradient(low="white",high="#0072B2",breaks=c(0,max(heat$fiscal_spending_current)),labels=function(x)format(x,scientific=TRUE,digits=2))+guides(fill=guide_colorbar(title.position="top",barwidth=12,barheight=.7))+labs(title="Gasto corrente por setor e periodo",x="Trimestres",y=NULL,fill="Gasto")+theme_paper
ggsave(file.path(RESULT_DIR,"gasto_corrente_setor_periodo.pdf"),p,width=11,height=9)

wedge<-sector_time[sector_time$sector_code%in%top_codes & sector_time$t<=CFG$plot_T,]; wedge$short<-substr(wedge$sector_name,1,37); wedge$regime<-factor(wedge$regime,levels=levels_r)
wlong<-rbind(data.frame(wedge[c("regime","t","short")],type="Discricionario",value=wedge$subsidy_discretionary),data.frame(wedge[c("regime","t","short")],type="Total",value=wedge$wedge_total))
p<-ggplot(wlong,aes(t,value,color=short,group=short))+geom_line(linewidth=.6)+facet_grid(type~regime,scales="free_y")+labs(title="Wedges setoriais",subtitle="Setores com gasto positivo",x="Trimestres",y="Wedge")+theme_paper+theme(legend.position="none")
ggsave(file.path(RESULT_DIR,"wedges_setoriais.pdf"),p,width=12,height=8)

summary$regime<-factor(summary$regime,levels=levels_r)
p<-ggplot(summary,aes(regime,relative_ramsey,color=regime))+geom_hline(yintercept=1,linetype=2,color="grey55")+geom_segment(aes(xend=regime,y=1,yend=relative_ramsey),linewidth=1)+geom_point(size=4)+geom_text(aes(label=sprintf("%.3fx",relative_ramsey)),vjust=-.8)+scale_y_log10()+scale_color_manual(values=cols,guide="none")+labs(title="Perda de welfare relativa ao Ramsey fiscal",x=NULL,y="Razao da perda (log)")+theme_paper+theme(axis.text.x=element_text(angle=15,hjust=1))
ggsave(file.path(RESULT_DIR,"welfare_relativo_ramsey.pdf"),p,width=9,height=6)

decomp<-rbind(data.frame(regime=summary$regime,component="Hiato",value=summary$loss_gap),data.frame(regime=summary$regime,component="Intrassetorial",value=summary$loss_within),data.frame(regime=summary$regime,component="Entre setores",value=summary$loss_across))
p<-ggplot(decomp,aes(regime,value,fill=component))+geom_col()+labs(title="Decomposicao da perda de welfare",x=NULL,y="Perda",fill=NULL)+theme_paper+theme(axis.text.x=element_text(angle=15,hjust=1))
ggsave(file.path(RESULT_DIR,"welfare_decomposicao.pdf"),p,width=9,height=6)

wa_summary <- rbind(
  data.frame(regime=summary$regime,component="Within",value=summary$loss_within),
  data.frame(regime=summary$regime,component="Across",value=summary$loss_across)
)
p<-ggplot(wa_summary,aes(regime,value,fill=component))+geom_col()+labs(title="Componentes do mandato fiscal",subtitle="Nos regimes estritos, o fiscal atribui peso 0,5 a cada componente",x=NULL,y="Perda descontada",fill=NULL)+theme_paper+theme(axis.text.x=element_text(angle=15,hjust=1))
ggsave(file.path(RESULT_DIR,"mandato_fiscal_within_across.pdf"),p,width=9,height=6)

wa_total_plot <- data.frame(regime=summary$regime,value=summary$within_across_loss)
p<-ggplot(wa_total_plot,aes(regime,value,color=regime))+geom_point(size=4)+scale_y_log10()+scale_color_manual(values=cols,guide="none")+labs(title="Perda within + across",subtitle="Escala logaritmica para tornar visiveis DC e CPI",x=NULL,y="Within + across (log)")+theme_paper+theme(axis.text.x=element_text(angle=15,hjust=1))
ggsave(file.path(RESULT_DIR,"mandato_fiscal_within_across_escala_log.pdf"),p,width=9,height=6)

wa_time_plot <- welfare_time[welfare_time$t<=CFG$plot_T,]
wa_time_plot$regime <- factor(wa_time_plot$regime,levels=levels_r)
p<-ggplot(wa_time_plot,aes(t,within_across_discounted,color=regime))+geom_line(linewidth=.8)+scale_color_manual(values=cols)+labs(title="Perda within + across ao longo do tempo",subtitle="Soma dos componentes, descontada em cada periodo",x="Trimestres",y="Perda descontada",color=NULL)+theme_paper
ggsave(file.path(RESULT_DIR,"mandato_fiscal_within_across_tempo.pdf"),p,width=9,height=6)

# Comparacao com o exercicio anterior, no qual o fiscal minimizava o welfare
# completo sob os mesmos targets, choque, persistencia, horizonte e capacidade.
old_mandate_file <- file.path(dirname(BASE_DIR),"resultados_fiscal_rubbo_corrigido_rho08_GPV005_T60","resumo_politicas.csv")
if (file.exists(old_mandate_file) && abs(CFG$rho_a-.8)<1e-14 && abs(CFG$G_share-.05)<1e-14 && CFG$T==60L) {
  old_mandate <- read.csv(old_mandate_file,check.names=FALSE)
  mandate_comparison <- rbind(
    data.frame(regime=old_mandate$regime,mandato_fiscal="Welfare completo",welfare=old_mandate$welfare,
               loss_gap=old_mandate$loss_gap,loss_within=old_mandate$loss_within,loss_across=old_mandate$loss_across,
               fiscal_spending_pv=old_mandate$fiscal_spending_pv),
    data.frame(regime=as.character(summary$regime),mandato_fiscal="0,5 within + 0,5 across",welfare=summary$welfare,
               loss_gap=summary$loss_gap,loss_within=summary$loss_within,loss_across=summary$loss_across,
               fiscal_spending_pv=summary$fiscal_spending_pv)
  )
  mandate_comparison$regime <- factor(mandate_comparison$regime,levels=levels_r)
  mandate_comparison$mandato_fiscal <- factor(mandate_comparison$mandato_fiscal,levels=c("Welfare completo","0,5 within + 0,5 across"))
  write.csv(mandate_comparison,file.path(RESULT_DIR,"comparacao_mandatos_fiscais.csv"),row.names=FALSE)
  p<-ggplot(mandate_comparison,aes(regime,welfare,fill=mandato_fiscal))+geom_col(position=position_dodge(width=.75),width=.68)+scale_y_log10()+labs(title="Efeito da mudanca do mandato fiscal",subtitle="Welfare social completo; menor e melhor",x=NULL,y="Perda de welfare (log)",fill="Mandato fiscal")+theme_paper+theme(axis.text.x=element_text(angle=15,hjust=1))
  ggsave(file.path(RESULT_DIR,"comparacao_mandatos_fiscais_welfare.pdf"),p,width=10,height=6)
}

# Comparacao automatica com o benchmark de capacidade fiscal de 1%, quando
# disponivel no mesmo diretorio de resultados.
baseline_file <- file.path(BASE_DIR,"resultados_fiscal_rubbo_impacto_preliminar","resumo_politicas.csv")
if (file.exists(baseline_file) && abs(CFG$rho_a-.1)<1e-14 && normalizePath(dirname(baseline_file)) != normalizePath(RESULT_DIR)) {
  baseline <- read.csv(baseline_file,check.names=FALSE)
  budget_comp <- rbind(
    data.frame(regime=baseline$regime,cenario="Orcamento 1%",welfare=baseline$welfare,max_tau_total=baseline$max_tau_total),
    data.frame(regime=as.character(summary$regime),cenario=paste0("Orcamento PV ",100*CFG$G_share,"%"),welfare=summary$welfare,max_tau_total=summary$max_tau_total)
  )
  budget_comp$regime <- factor(budget_comp$regime,levels=levels_r)
  budget_comp$cenario <- factor(budget_comp$cenario,levels=unique(budget_comp$cenario))
  write.csv(budget_comp,file.path(RESULT_DIR,"comparacao_orcamentos.csv"),row.names=FALSE)
  p<-ggplot(budget_comp,aes(regime,welfare,fill=cenario))+geom_col(position=position_dodge(width=.75),width=.68)+labs(title="Efeito de ampliar a capacidade fiscal",subtitle="Perda de welfare: menor e melhor",x=NULL,y="Perda",fill=NULL)+theme_paper+theme(axis.text.x=element_text(angle=15,hjust=1))
  ggsave(file.path(RESULT_DIR,"comparacao_orcamentos_welfare.pdf"),p,width=9,height=6)
  p<-ggplot(budget_comp,aes(regime,max_tau_total,fill=cenario))+geom_col(position=position_dodge(width=.75),width=.68)+geom_hline(yintercept=CFG$tau_max,linetype=2,color="grey45")+labs(title="Maior wedge total com mais capacidade fiscal",subtitle=paste0("Linha tracejada: limite tau_max = ",CFG$tau_max),x=NULL,y="Maior wedge total",fill=NULL)+theme_paper+theme(axis.text.x=element_text(angle=15,hjust=1))
  ggsave(file.path(RESULT_DIR,"comparacao_orcamentos_wedge.pdf"),p,width=9,height=6)
}

report<-c(
  "RAMSEY SOCIAL E FISCAL LIDER COM MANDATO WITHIN + ACROSS",
  "",
  "DESENHO INSTITUCIONAL",
  "Ramsey fiscal: as autoridades escolhem conjuntamente politica monetaria e subsidios para minimizar o welfare completo (hiato + within + across).",
  "DC, CPI, ADC-SS e ADC-Natural: o fiscal e lider e minimiza 0,5*within + 0,5*across; o Banco Central e seguidor e zera exatamente o indice indicado.",
  "A perda social completa e calculada para todos os regimes como criterio externo de comparacao com Ramsey.",
  "",
  paste0("Choque: ",CFG$shock,"% em 211000 - ",oil_name,"; persistencia rho_a=",CFG$rho_a),
  paste0("T=",CFG$T," trimestres; parcela PV do orcamento=",100*CFG$G_share,"%; G_bar=",CFG$G_bar,"; tau_max=",CFG$tau_max),
  paste0("Periodos ativos resolvidos: ",nT_active," de ",nT_full,"; limiar da cauda=",CFG$active_shock_tol),
  "",
  "UNIDADES: variaveis de Rubbo e x em pontos percentuais; wedge e gasto usam x/100.",
  "A capacidade fiscal e uma fracao do produto de SS em valor presente no horizonte, com Y_bar=1.",
  "IMPORTANTE: a calibracao e as IRFs de Rubbo sao trimestrais.",
  "Este benchmark aplica as equacoes de impacto periodo a periodo.",
  "Expectativas e o estado acumulado de precos relativos estao desligados.",
  "A cauda abaixo do limiar e preenchida com zeros, pois nesta versao nao retroage sobre periodos anteriores.",
  "Portanto, os resultados sao preliminares e comparaveis aos exercicios de impacto anteriores; nao substituem a solucao dinamica completa.",
  "O pequeno ridge sobre os subsidios e apenas regularizacao numerica e vale 1e-10.",
  "",
  "RESUMO",
  capture.output(print(summary,row.names=FALSE,digits=8)),
  "",
  "TESTES",
  capture.output(print(tests,row.names=FALSE))
)
writeLines(report,file.path(RESULT_DIR,"relatorio_resultados.txt"),useBytes=TRUE)
message("Concluido: ",normalizePath(RESULT_DIR))
