library(doParallel)
library(foreach)
library(BayesCER)

# DGP
n_vec = c( 10, 100, 1000)
N_vec = c( 10, 100, 1000, 2000)
alpha_vec = c(0.1, 0.2, 0.3)
scenario_mat = expand.grid(N_vec, alpha_vec)

# hyperparameters
K = 2

N_rep = 100


set.seed(1)
all_seeds <- sample.int(
  .Machine$integer.max,
  nrow(scenario_mat)
)

set.seed(2)
seed_array <- array(
  sample.int(.Machine$integer.max,
             nrow(scenario_mat) * length(n_vec) * N_rep),
  dim = c(nrow(scenario_mat), length(n_vec), N_rep)
)

n_cores = max( (1:detectCores())[ N_rep %% (1:detectCores())==0 ] )


project_path = getwd()

out_path = paste0(project_path, "/data")
if (!dir.exists( out_path )) {
  dir.create(out_path)
}

myCluster <- makeCluster(n_cores, type = "PSOCK")

st_all <- Sys.time()
registerDoParallel(myCluster)
for( s in 1:nrow(scenario_mat)){

  set.seed(all_seeds[s])

  N = scenario_mat[s,1]
  M = choose(N,2)


  alpha = scenario_mat[s,2]


  # DGP centroid
  C_mat = BayesCER::generate_sbm_fast(N, K = 2,
                                      intra_prob = 0.8, inter_prob = 0.1,
                                      z = sample(seq_len(K), N, TRUE))
  C = BayesCER:::from_full_adj_to_low_adj(C_mat)


  for( n in n_vec ){

    folder <- paste0(out_path,
                     "/n_", n,
                     "_N_",  N,
                     "_alpha_", alpha)


    if (!dir.exists( folder )) {
      dir.create(folder)
    }

    foreach(r = 1:N_rep,
            .packages = c("Rcpp","BayesCER")
    ) %dopar% {

      seed_snr = seed_array[s, which(n_vec == n), r]
      set.seed(seed_snr)

      # generate synthetic data
      G_sum <- as.integer(rbinom(M,n,alpha+(1-2*alpha)*C))

      saveRDS(G_sum, paste0(folder, "/n_", n,
                           "_N_",  N, "_alpha_", alpha, "_rep_", r, ".rds" ) )
      rm(G_sum)
      gc()

      print(paste0("n_", n,
                   "_N_",  N,
                   "_alpha_", alpha,
                   "_rep_", r ))

    }
  }
}
stopCluster(myCluster)
en_all <- Sys.time()
en_all - st_all



