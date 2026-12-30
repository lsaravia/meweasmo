#include <Rcpp.h>
// [[Rcpp::plugins(cpp11)]]

using namespace Rcpp;

// Core of metaWebNetAssemblyBiomass(), the arguments are checked by the R function.
// metaW[i,j] true if j consumes i. ini is the biomass of each species.
// toDetritus(i,k) and unassimilated(i,k): fractions of the non-predatory deaths of i, and of what is
// eaten of i and not assimilated, that go to the detritus node k. The rest leaves the system.
// If cycle is false both are ignored.

// [[Rcpp::export(name = ".biomassAssemblyCore")]]
List biomassAssemblyCore(LogicalMatrix metaW, NumericVector w, NumericVector r, NumericVector K,
                         NumericMatrix a, NumericMatrix h, double q, NumericMatrix omega,
                         NumericMatrix delta, NumericVector e, NumericVector x, NumericVector d,
                         NumericVector s, NumericVector m, NumericVector ini, int time,
                         int steps, double theta, bool cycle, NumericMatrix toDetritus,
                         NumericMatrix unassimilated) {

  const int S = metaW.nrow();
  const double tau = 1.0 / steps;

  // links, ordered by resource
  std::vector<int> res, con;
  std::vector<std::vector<int>> losses(S), feeds(S);    // links where species is resource / consumer
  for(int i=0; i<S; i++)
    for(int j=0; j<S; j++)
      if(metaW(i,j)) {
        losses[i].push_back(res.size());
        feeds[j].push_back(res.size());
        res.push_back(i);
        con.push_back(j);
      }
  const int L = res.size();

  // detritus cycle: transfers from a species to a detritus node, with their fraction
  std::vector<int> dFrom, dTo, uFrom, uTo;
  if(cycle)
    for(int i=0; i<S; i++)
      for(int k=0; k<S; k++) {
        if(toDetritus(i,k)>0) { dFrom.push_back(i); dTo.push_back(k); }
        if(unassimilated(i,k)>0) { uFrom.push_back(i); uTo.push_back(k); }
      }
  std::vector<bool> detritus(S, false);                              // receives from the cycle
  for(int k : dTo) detritus[k] = true;
  for(int k : uTo) detritus[k] = true;
  std::vector<double> dead(S), unas(S);                               // in one step
  NumericVector totDead(S), totUnas(S), totInput(S);                  // cumulative

  std::vector<double> B(ini.begin(), ini.end()), phi(L), eaten(L), flow(L, 0.0);
  std::vector<double> production(S), gain(S), metab(S);

  NumericMatrix out(S, time), bal(time, 4);
  IntegerVector Sp(time), Lk(time);
  std::vector<int> fTime, fRes, fCon;
  std::vector<double> fBio;
  double totProd = 0, totImm = 0, totResp = 0, totExp = 0;
  bool warned = false;

  auto record = [&](int t) {
    for(int i=0; i<S; i++) {
      out(i,t) = B[i];
      if(B[i]>0) Sp[t] += 1;
    }
    for(int l=0; l<L; l++)
      if(B[res[l]]>0 && B[con[l]]>0) Lk[t] += 1;
    bal(t,0) = totProd; bal(t,1) = totImm; bal(t,2) = totResp; bal(t,3) = totExp;
  };
  record(0);

  for(int t=1; t<time; t++) {
    checkUserInterrupt();
    for(int n=0; n<steps; n++) {

      // Feeding rates (biomass per unit of time) with the state at the start of the step
      for(int j=0; j<S; j++) {
        if(feeds[j].empty()) continue;
        if(B[j]<=0) {
          for(int l : feeds[j]) phi[l] = 0;
          continue;
        }
        double denom = 1;
        for(int k=0; k<S; k++) {
          if(delta(k,j)==0) continue;
          denom += delta(k,j) * (k==j ? std::max(B[j]-w[j], 0.0) : B[k]);
        }
        for(int l : feeds[j]) {
          const int i = res[l];
          phi[l] = omega(i,j) * a(i,j) * (B[i]>0 ? std::pow(B[i], 1+q) : 0.0);
          denom += phi[l] * h(i,j);
        }
        for(int l : feeds[j]) phi[l] *= B[j] / denom;
      }

      std::fill(eaten.begin(), eaten.end(), 0.0);
      std::fill(gain.begin(), gain.end(), 0.0);
      std::fill(dead.begin(), dead.end(), 0.0);
      std::fill(unas.begin(), unas.end(), 0.0);

      // Metabolism is evaluated with the biomass at the start of the step
      for(int i=0; i<S; i++) metab[i] = x[i] * B[i] * tau;

      // Losses: draw the total number of individuals lost by each species and then
      // split it among causes (multinomial), so no consumer has priority
      for(int i=0; i<S; i++) {
        production[i] = 0;
        const double Bi = B[i];
        if(Bi<=0) continue;

        double excess = 0;
        if(r[i]>0) {
          const double free = 1 - Bi/K[i];
          if(free>0) production[i] = r[i] * Bi * free;
          else excess = -r[i] * Bi * free;
        }
        const double death = d[i]*Bi + s[i]*Bi*Bi + excess;
        double total = death;
        for(int l : losses[i]) total += phi[l];

        if(!warned && (total/Bi + x[i]) * tau > 1) {
          warning("some per capita loss rate times tau is greater than 1, use a smaller tau");
          warned = true;
        }
        if(total<=0) continue;

        double events = R::rpois(total * tau / w[i]);
        events = std::min(events, std::ceil(Bi / w[i]));
        if(events<=0) continue;
        const double removed = std::min(events * w[i], Bi);
        const double unit = removed / events;

        double left = events, rest = total;
        for(int l : losses[i]) {
          if(left<=0) break;
          if(phi[l]<=0) continue;
          const double p = std::min(phi[l]/rest, 1.0);
          const double k = R::rbinom(left, p);
          eaten[l] = k * unit;
          left -= k;
          rest -= phi[l];
          if(rest<=0) break;
        }
        // the remaining events are non-predatory deaths, exported from the system.
        // Without deaths they only remain by rounding: give them to the last consumer
        if(left>0 && death<=0) {
          for(int k=losses[i].size()-1; k>=0; k--) {
            const int l = losses[i][k];
            if(phi[l]>0) { eaten[l] += left * unit; left = 0; break; }
          }
        }
        totExp += left * unit;
        dead[i] += left * unit;
        B[i] -= removed;
        if(B[i]<0) B[i] = 0;
      }

      // Metabolism
      for(int i=0; i<S; i++) {
        const double resp = std::min(metab[i], B[i]);
        B[i] -= resp;
        totResp += resp;
      }

      // Gains from feeding
      for(int l=0; l<L; l++) {
        if(eaten[l]<=0) continue;
        const int i = res[l];
        gain[con[l]] += e[i] * eaten[l];
        totExp += (1 - e[i]) * eaten[l];        // not assimilated
        unas[i] += (1 - e[i]) * eaten[l];
        flow[l] += eaten[l];
      }

      for(int i=0; i<S; i++) {
        B[i] += gain[i];
        if(production[i]>0) {
          const double p = R::rpois(production[i] * tau / w[i]) * w[i];
          B[i] += p;
          totProd += p;
        }
        if(m[i]>0) {
          const double im = R::rpois(m[i] * tau) * w[i];
          B[i] += im;
          totImm += im;
        }
        // Extinction, not for detritus: it is not a population and it would be
        // lost when it receives less than theta*w in a step
        if(!detritus[i] && B[i]>0 && B[i] < theta*w[i]) {
          totExp += B[i];
          dead[i] += B[i];
          B[i] = 0;
        }
      }

      // Detritus cycle: what goes to a detritus node is not exported
      if(cycle) {
        auto transfer = [&](int k, double amount) {
          B[k] += amount;
          totExp -= amount;
          totInput[k] += amount;
        };
        for(size_t l=0; l<dFrom.size(); l++)
          transfer(dTo[l], toDetritus(dFrom[l],dTo[l]) * dead[dFrom[l]]);
        for(size_t l=0; l<uFrom.size(); l++)
          transfer(uTo[l], unassimilated(uFrom[l],uTo[l]) * unas[uFrom[l]]);
        for(int i=0; i<S; i++) {
          totDead[i] += dead[i];
          totUnas[i] += unas[i];
        }
      }
    }

    record(t);
    for(int l=0; l<L; l++) {
      if(flow[l]>0) {
        fTime.push_back(t+1);
        fRes.push_back(res[l]+1);
        fCon.push_back(con[l]+1);
        fBio.push_back(flow[l]);
        flow[l] = 0;
      }
    }
  }

  LogicalMatrix A(S,S);
  for(int l=0; l<L; l++)
    if(B[res[l]]>0 && B[con[l]]>0) A(res[l],con[l]) = true;

  colnames(bal) = CharacterVector::create("production", "immigration", "respiration", "export");

  List result = List::create(Named("B") = out,
                      Named("S") = Sp,
                      Named("L") = Lk,
                      Named("A") = A,
                      Named("flows") = DataFrame::create(Named("time") = fTime,
                                                         Named("resource") = fRes,
                                                         Named("consumer") = fCon,
                                                         Named("biomass") = fBio),
                      Named("balance") = bal);
  if(cycle)
    result["detritus"] = DataFrame::create(Named("deaths") = totDead,
                                           Named("unassimilated") = totUnas,
                                           Named("input") = totInput);
  return result;
}
