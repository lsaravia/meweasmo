#include <Rcpp.h>
// [[Rcpp::plugins(cpp11)]]

using namespace Rcpp;

//#define DBG(MSG,X) Rcpp::Rcout << MSG << X << std::endl;
//#define DBG4(MSG,X,XX,Y,Z) Rcpp::Rcout << MSG << X << " " << XX << " " << Y << " " << Z << std::endl;
#define DBG(MSG,X) 
#define DBG4(MSG,X,XX,Y,Z) 



// A process of the GLV model: its rate is k * N[a] * N[b] (N[a] or N[b] omitted when negative) 
// and each event removes one individual of `loss` and/or adds one of `gain`
struct Process { double k; int a, b, loss, gain; };

static std::vector<Process> buildProcesses(NumericMatrix A, NumericVector r, NumericVector m) {
  std::vector<Process> P;
  const int rho = A.nrow();
  
  auto add = [&P](double k, int a, int b, int loss, int gain) {
    if(k>0) P.push_back({k, a, b, loss, gain});
  };
  
  for(int i=0; i<rho; i++) {
    add(m[i], -1, -1, -1, i);                        // immigration
    add(r[i], i, -1, -1, i);                         // intrinsic births
    add(-r[i], i, -1, i, -1);                        // intrinsic deaths
    add(A(i,i), i, i, -1, i);
    add(-A(i,i), i, i, i, -1);                       // self-limitation
    for(int j=0; j<rho; j++) {
      if(i==j || A(i,j)==0) continue;
      if(A(i,j)<0 && A(j,i)>0) {                     // j eats i
        const double loss = -A(i,j), gain = A(j,i);
        add(std::min(loss,gain), i, j, i, j);        // prey lost and predator born
        add(loss-gain, i, j, i, -1);                 // prey lost only
        add(gain-loss, i, j, -1, j);                 // predator born only
      } else if(A(i,j)>0 && A(j,i)<0) {
        continue;                                    // i eats j, added when i and j are swapped
      } else {
        add(A(i,j), i, j, -1, i);
        add(-A(i,j), i, j, i, -1);
      }
    }
  }
  return P;
}


//' Simulation of an Assembly process from a Meta-web with stochastic Generalized Lotka-Volterra dynamics
//'
//' Simulates the assembly of a local community from a regional meta-web where the local population 
//' dynamics follow a stochastic generalized Lotka-Volterra (GLV) model with immigration. 
//' In contrast to [metaWebNetAssembly()] and [metaWebNetAssemblyCT()], species are not 
//' present or absent by definition: populations are integer abundances, a species arrives through 
//' immigration, and it is considered present while its abundance is greater than zero. 
//' Extinctions, including secondary extinctions of consumers that lose their resources, are not imposed 
//' by rules but emerge from the dynamics (demographic stochasticity and interactions).
//' 
//' The abundance \eqn{N_i} of species \eqn{i} changes in time according to
//' \deqn{\frac{dN_i}{dt} = N_i \left( r_i + \sum_j A_{ij} N_j \right) + m_i}{dN_i/dt = N_i (r_i + sum_j A_ij N_j) + m_i}
//' where \eqn{r_i} is the intrinsic growth rate (`r`), \eqn{A_{ij}}{A_ij} the interaction matrix (`metaW`) 
//' and \eqn{m_i} a constant immigration rate (`m`). 
//' 
//' The model is integrated with the tau-leap method \\[1\\]: time is divided in steps of size `tau`, 
//' and in each step the number of events of **each process** is drawn from a Poisson distribution 
//' with mean equal to its rate times `tau`. The processes are:
//' * immigration, with rate \eqn{m_i};
//' * intrinsic births (\eqn{r_i > 0}) or deaths (\eqn{r_i < 0}), with rate \eqn{|r_i| N_i}{|r_i| N_i};
//' * self-limitation deaths, with rate \eqn{|A_{ii}| N_i^2}{|A_ii| N_i^2} (births if \eqn{A_{ii} > 0}{A_ii > 0});
//' * predation: an event removes one prey `i` and adds one predator `j`, with rate 
//'   \eqn{-A_{ij} N_i N_j}{-A_ij N_i N_j}. When the gain of the predator is smaller than the loss of the prey 
//'   (\eqn{A_{ji} < -A_{ij}}{A_ji < -A_ij}), only the fraction \eqn{A_{ji} / -A_{ij}}{A_ji / -A_ij} 
//'   of the events adds a predator (the excess is handled in the same way if the gain is greater than the loss);
//' * the other interactions, one process for each non-zero \eqn{A_{ij}}{A_ij}, with rate 
//'   \eqn{|A_{ij}| N_i N_j}{|A_ij| N_i N_j}, a birth of `i` if positive or a death if negative.
//' 
//' Sampling the processes separately, instead of the net rate of each species, keeps the demographic 
//' stochasticity when births and deaths are balanced. The number of deaths is limited to the individuals 
//' available. Processes are updated sequentially within a step, so each one uses the abundances already 
//' changed by the previous ones. 
//' 
//' The signs of the interaction matrix define the type of interaction between species `i` and `j`:
//' * `metaW[i, j] < 0` and `metaW[j, i] > 0`: predator-prey, `j` is the predator and `i` the prey.
//' * `metaW[i, j] > 0` and `metaW[j, i] > 0`: mutualism.
//' * `metaW[i, j] < 0` and `metaW[j, i] < 0`: competition.
//' * `metaW[i, j] != 0` and `metaW[j, i] == 0`: commensalism (if positive) or amensalism (if negative).
//' * `metaW[i, i] < 0`: self-limitation (density dependence). Without it, or without negative 
//'   interactions, abundances can grow without bound.
//' 
//' Parameters of this kind of matrix can be generated at random with [generateRandomGLVadjMat()] 
//' (structure) and [generateGLVparmsFromAdj()] (interaction strengths, `r` and `m`). 
//' 
//' @references
//' 
//' 1. Gillespie, D. T. (2001). Approximate accelerated stochastic simulation of chemically reacting systems. 
//' Journal of Chemical Physics, 115(4), 1716–1733. https://doi.org/10.1063/1.1378322
//'
//' @param metaW  Numeric square matrix with the interaction coefficients \eqn{A_{ij}}{A_ij} of the meta-web: 
//'               the effect of species `j` on the per capita growth rate of species `i`, in 
//'               `metaW[i, j]`. The values and the signs are the parameters of the GLV model, 
//'               the diagonal is the self-limitation.
//' @param m      Numeric vector of length `nrow(metaW)`, immigration rate of each species, in individuals 
//'               per unit of time. It is not a probability: a species with `m > 0` receives immigrants 
//'               continuously, even when it is locally absent. Use 0 for species that should not migrate.
//' @param r      Numeric vector of length `nrow(metaW)`, intrinsic per capita growth rate of each species. 
//'               It could be negative (e.g. consumers that need resources to persist).
//' @param ini    Numeric vector with the initial abundance of each species (length `nrow(metaW)`), or a single
//'               value that is recycled to all species (e.g. 0 for an initially empty community).
//'               Values are truncated to integers.
//' @param time   Number of time points of the simulation. The initial condition is time point 1 
//'               and the state is recorded at each time unit, so the simulation covers `time - 1` time units.
//' @param tau    Size of the integration step of the tau-leap method, in time units. Each time unit is divided 
//'               in `1/tau` steps, so `1/tau` should be an integer. Smaller values are more accurate but slower.
//' @return       A list with:
//' * `S`: integer vector of length `time`, number of species present (abundance > 0) at each time point.
//' * `L`: integer vector of length `time`, number of directed links at each time point, that is 
//'   the number of non-zero interactions of `metaW` between present species; a predator-prey 
//'   interaction counts as one link (from prey to predator), other interactions count in each direction 
//'   in which they are non-zero.
//' * `STime`: integer matrix of dimension `nrow(metaW)` x `time` with the abundance of each species 
//'   (rows) at each time point (columns).
//' * `A`: logical adjacency matrix of the links in the last time point, `A[i, j]` is `TRUE` if 
//'   there is a link from `i` to `j` (for predator-prey from the prey to the predator).
//' @seealso [metaWebNetAssembly()] and [metaWebNetAssemblyCT()] for models with presence/absence 
//' dynamics, [generateGLVparmsFromAdj()] to generate the parameters.
//' @examples
//' # Predator-prey dynamics with immigration
//' A <- matrix(c(-0.001, -0.08,
//'                0.01,   0   ), nrow = 2, byrow = TRUE)
//' set.seed(123)
//' out <- metaWebNetAssemblyGLV(A, m = c(0.1, 0.2), r = c(1.5, -0.25), ini = c(0, 0), 
//'                              time = 50, tau = 0.1)
//' matplot(t(out$STime), type = "l", lty = 1, xlab = "Time", ylab = "Abundance")
//' out$S
//' 
//' # Random meta-web of 20 species, starting from an empty community
//' set.seed(1)
//' adj <- generateRandomGLVadjMat(20, 0.2, c(0.1, 0.3, 0.3, 0.15, 0.15))
//' parms <- generateGLVparmsFromAdj(adj, ef = 0.1, predIntAvg = 0.01, migrAvg = 0.01)
//' out <- metaWebNetAssemblyGLV(parms$interM, parms$m, parms$r, ini = 0, time = 100, tau = 0.1)
//' plot(out$S, type = "l", xlab = "Time", ylab = "Number of species")
//' @export
// [[Rcpp::export]]
List metaWebNetAssemblyGLV(NumericMatrix metaW,NumericVector m, NumericVector r, NumericVector ini, int time, double tau=0.01) {
  
  IntegerVector SL(time);      // Species with links vector, the total number of species could be bigger. 

  IntegerVector LL(time);
  auto rho = metaW.nrow();     // meta web should be a square matrix
  
  LogicalMatrix A(rho,rho);   // Local adyacency matrix
  IntegerVector Spc(rho);     // Vector of species populations
  IntegerMatrix ST(rho,time); // Vector of species populations in time

  // Initial values: a vector of length nrow(metaW), or a single value recycled to all species
  if(ini.size()==1) {
    std::fill(Spc.begin(), Spc.end(), (int) ini[0]);
  } else if(ini.size()==rho) {
    for(auto i=0; i<rho; i++) Spc[i] = (int) ini[i];
  } else {
    stop("ini must have length 1 or nrow(metaW)");
  }
  if(m.size()!=rho || r.size()!=rho)
    stop("m and r must have length nrow(metaW)");

  // Fill directed adyacency matrix A and number of species SL
  //
  for(auto i=0; i<rho; i++ ) {
    if(Spc[i]>0){
      SL[0]+=1;                 
      ST(i,0)=Spc[i];
    
      for( auto j=0; j<rho; j++) {
        if(Spc[j]>0 && metaW(i,j)!=0 && i!=j){
          if(metaW(i,j)<0 && metaW(j,i)>0){ // predator prey
            A(i,j)=true;
            A(j,i)=false;
          } else if(metaW(i,j)>0 && metaW(j,i)<0) {
            A(i,j)=false;
            A(j,i)=true;
          } else
            A(i,j)=true;
        }
      }
    }
  }
  LL[0] = sum(A);  
  
  
  DBG("Initial values: ",Spc)
  DBG("SL[t]:  ",SL[0])
  DBG("LL[t]:  ",LL[0])
    
  // Calculate the number of inner steps
  auto tauSteps = 1.0/tau;
  const std::vector<Process> processes = buildProcesses(metaW, r, m);
  
  for(auto t=1; t<time; ++t){
    
    DBG("\n============ t: ",t)
    
    for(auto n=0; n<tauSteps; ++n){

      // Lotka-Volterra dynamics Tau-leap method, one Poisson draw for each process
      //  
      for(const auto& p : processes) {

        double rate = p.k * tau;
        if(p.a>=0) rate *= Spc[p.a];
        if(p.b>=0) rate *= Spc[p.b];
        if(rate<=0) continue;

        double events = R::rpois(rate);
        if(p.loss>=0) {
          events = std::min(events, (double) Spc[p.loss]);
          Spc[p.loss] -= events;
        }
        if(p.gain>=0) Spc[p.gain] += events;
        DBG("Populations: ",Spc)
      }
    }
    
    // End of tauStep cycle

    // Fill adyacency matrix A to determine directed Links and number of species SL 
    //
    std::fill(A.begin(),A.end(),false);
    for(auto i=0; i<rho; i++ ) {
      if(Spc[i]>0){
        SL[t]+=1;    
        ST(i,t)=Spc[i];
        
        for( auto j=0; j<rho; j++) {
          if(Spc[j]>0 && metaW(i,j)!=0 && i!=j){
            if(metaW(i,j)<0 && metaW(j,i)>0){ // predator prey
              A(i,j)=true;
              A(j,i)=false;
            } else if(metaW(i,j)>0 && metaW(j,i)<0) {
              A(i,j)=false;
              A(j,i)=true;
            } else
              A(i,j)=true;
          }
        }
      } 
    }
    
    // number of directed links LL
    //
    LL[t] = sum(A);  

    DBG("Links :", LL[t])
    DBG("Species:",SL[t])
    DBG("Spc:",Spc)

  }

  return List::create(Named("S") = SL,
                      Named("L") = LL,
                      Named("STime") = ST,
                      Named("A") = A);

 
}


/*** R
set.seed(123)

# Predator Prey dynamics
#
A <- matrix(c(-0.001, -0.08,
               0.01, 0   ),nrow = 2,byrow=TRUE)

r <- c(1.5,-0.25)
m <- c(.1,.2)
ini <- c(0,0)
#NumericMatrix metaW,NumericVector m, NumericVector r, NumericVector ini, int time, double tau=0.01)
A1 <- metaWebNetAssemblyGLV(A,m,r,ini,20,0.1)


# 3 Species Chain dynamics
#
A <- matrix(c(-0.001, -0.01, 0,
                0.001,  0   , -0.01,
                   0,  0.002, 0),nrow = 3,byrow=TRUE)

r <- c(0.1,-0.001,-0.03)
m <- c(.1,.1,.1)
ini <- c(10,10,10)
#NumericMatrix metaW,NumericVector m, NumericVector r, NumericVector ini, int time, double tau=0.01)
A1 <- metaWebNetAssemblyGLV(A,m,r,ini,100,0.1)
A1
df <- as.data.frame(t(A1$STime))
df$Time <- 1:100
require(tidyr)
df <- gather(df,key="Species",value="N", V1:V3)
require(ggplot2)
ggplot(df, aes(Time,N,colour=Species)) + geom_line()


*/
