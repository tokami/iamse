
#include <iostream>
#include <Rcpp.h>

using namespace Rcpp;

// Growth-type groups (see R/gtg.R): vectors at age are stacked over the
// groups, nas age-season groups each; every group receives 1 / ngtg of the
// recruits. nas = 0 means a single group.
int n_groups(int n, int nas){
  if(nas <= 0 || n <= nas) return 1;
  return n / nas;
}

// ageing by one season, group by group (as age_naas() in R)
void age_c(NumericVector& N, int nas, int indage0){
  int ng = n_groups(N.size(), nas);
  int na = N.size() / ng;
  for(int g=0; g<ng; g++){
    int o = g * na;
    N(o+na-1) = N(o+na-1) + N(o+na-2);
    for(int a=(na-2); a>0; a--){
      N(o+a) = N(o+a-1);
    }
    N(o+indage0-1) = 0;
  }
}

// recruitment, split equally over the groups (as rec_naas() in R)
void rec_c(NumericVector& N, double rec, int nas, int indage0){
  int ng = n_groups(N.size(), nas);
  int na = N.size() / ng;
  for(int g=0; g<ng; g++){
    N(g*na + indage0-1) = rec / ng;
  }
}

NumericVector init_dist1(NumericVector MAA, NumericVector FAA, double R0, NumericVector spawning, int indage0){

  int asmax = MAA.size();
  int ns = spawning.size();
  NumericMatrix NAA(asmax, ns);
  NumericMatrix NAA2(asmax, ns);
  NumericVector NAAS(asmax);
  NumericVector ZAA(asmax);

  // initalise
  for(int a=0; a<asmax; a++){
    NAAS(a) = 0.0;
    for(int s=0; s<ns; s++){
      NAA(a,s) = 0.0;
      NAA2(a,s) = 0.0;
    }
  }

  // total mortality
  for(int a=0; a<asmax; a++){
    ZAA(a) = MAA(a) + FAA(a);
  }
  // distribution each season
  for(int s=0; s<ns; s++){
    NAA(indage0-1,s) = R0 * spawning(s);
    for(int a=indage0; a<asmax; a++){
      NAA(a,s) = NAA(a-1,s) * exp(-ZAA(a-1));
    }
  }
  // only keep age groups present relative to end of year (last season)
  int sstar = -1;
  for(int s=0; s<ns; s++){
    int j=ns-s+indage0-1;  // differs to R as s=[0,ns-1], ns-1, and indage0-1
    while(j < asmax){
      NAA2(j,s) = NAA(j,s);
      // season whose age-season groups land on the plus group
      if(j == asmax-1) sstar = s;
      j += ns;
    }
  }
  // plus group: each season's contribution is discounted by the number of
  // seasons it has already spent in the plus group at the start of season 1,
  // then accumulated over all past years at the plus group's annual survival
  // exp(-ns * ZAA(asmax-1)). Must stay identical to init_dist_r() in R/utility.R.
  double plusdenom = 1 - exp(-ns * ZAA(asmax-1));
  for(int s=0; s<ns; s++){
    int d = ((sstar - s) % ns + ns) % ns;
    NAA2(asmax-1,s) = NAA(asmax-1,s) * exp(-d * ZAA(asmax-1)) / plusdenom;
  }
  // combine seasons
  for(int a=0; a<asmax; a++){
    for(int s=0; s<ns; s++){
      NAAS(a) += NAA2(a,s);
    }
  }
  // remove recruits
  NAAS(indage0-1) = 0;

  return NAAS;

}


// Equilibrium numbers per age-season group (unfished at FAA = 0) for the
// recruitment R0; with growth-type groups (nas > 0 and longer vectors) group
// by group. Must stay identical to init_dist_r() in R/utility.R.
// [[Rcpp::export]]
NumericVector init_dist(NumericVector MAA, NumericVector FAA, double R0,
                        NumericVector spawning, int indage0, int nas = 0){
  int ng = n_groups(MAA.size(), nas);
  if(ng == 1) return init_dist1(MAA, FAA, R0, spawning, indage0);
  NumericVector out(MAA.size());
  for(int g=0; g<ng; g++){
    NumericVector Mg(nas), Fg(nas);
    for(int a=0; a<nas; a++){ Mg(a) = MAA(g*nas+a); Fg(a) = FAA(g*nas+a); }
    NumericVector Ng = init_dist1(Mg, Fg, R0 / ng, spawning, indage0);
    for(int a=0; a<nas; a++) out(g*nas+a) = Ng(a);
  }
  return out;
}


// Recruitment from the stock-recruitment function for spawning biomass SSB.
// SPR (unfished spawning biomass per recruit) is only used by "bevholt".
// Used both by sim_pop() and by eq_rec_cpp(), so the two cannot diverge.
double srfun(std::string SR, double SSB, double SPR, double R0, double h,
             double bp, double recBeta, double recGamma, double recAlpha){
  double rec = 0.0;
  if(SR == "bevholt"){
    rec = 4 * h * R0 * SSB / (SPR * R0 * (1-h) + SSB * (5*h-1));
  }else if(SR == "ricker"){
    rec = bp * SSB * exp(-recBeta * SSB);
  }else if(SR == "average"){
    rec = R0;
  }else if(SR == "hockey-stick"){
    if(SSB > bp){
      rec = R0;
    }else{
      rec = SSB * R0/bp;
    }
  }else if(SR == "bent-hyperbola"){
    rec = recBeta * (SSB + sqrt(pow(bp,2) + pow(recGamma,2)/4) -
                     sqrt(pow(SSB-bp,2) + pow(recGamma,2)/4));
  }else if(SR == "bevholt2"){
    rec = SSB > 0 ? SSB / (recAlpha + recBeta * SSB) : 0.0;
  }else{
    stop("Stock-recruitment function '" + SR + "' not known.");
  }
  return rec;
}


// Unfished spawning biomass per recruit in season s, as sim_pop() computes it
// for the Beverton-Holt function.
double spr_season(NumericVector MAA, NumericVector mat, NumericVector weight,
                 NumericVector spawning, int indage0, int s, double fecun,
                 double pzbm, int nas){
  int asmax = MAA.size();
  NumericVector F0(asmax);
  NumericVector N = init_dist(MAA, F0, 1.0, spawning, indage0, nas);
  // the season loop up to the start of season s, with the recruits of the
  // earlier spawning seasons (as get_ssb0() in R)
  for(int k=0; k<s; k++){
    rec_c(N, spawning(k), nas, indage0);
    for(int a=0; a<asmax; a++){
      N(a) = N(a) * exp(-MAA(a));
    }
    age_c(N, nas, indage0);
  }
  double SPR = 0.0;
  for(int a=0; a<asmax; a++){
    SPR += N(a) * mat(a) * weight(a) * fecun * exp(-pzbm * MAA(a));
  }
  return SPR;
}


// Equilibrium annual recruitment under constant mortality.
//
// With constant recruitment R the population is R * init_dist(MAA, FAA, 1),
// an exact equilibrium of sim_pop()'s season loop, so the spawning biomass in
// season s is R * phi(s), with phi(s) the spawning biomass per recruit. The
// equilibrium R solves R = SR(R * phi(s)). For all implemented functions
// SR(S)/S does not increase with S, so q(R) = SR(R phi)/R - 1 has at most one
// sign change and is found by bisection on log(R). With several spawning
// seasons the spawning-weighted mean over seasons is returned. Returns 0 if
// the stock cannot persist.
//
// [[Rcpp::export]]
double eq_rec_cpp(NumericVector MAA, NumericVector FAA, NumericVector mat,
             NumericVector weight, double pzbm, NumericVector spawning,
             int indage0, std::string SR, double R0, double h, double bp,
             double recBeta, double recGamma, int nas = 0,
             double recAlpha = 0.0){

  int asmax = MAA.size();
  int ns = spawning.size();
  double fecun = 1.0;
  NumericVector ZAA = MAA + FAA;
  NumericVector N = init_dist(MAA, FAA, 1.0, spawning, indage0, nas);
  NumericVector phi(ns);
  NumericVector spr(ns);

  // one year of sim_pop()'s season loop with recruitment 1
  for(int s=0; s<ns; s++){
    phi(s) = 0.0;
    for(int a=0; a<asmax; a++){
      phi(s) += N(a) * mat(a) * weight(a) * exp(-pzbm * ZAA(a));
    }
    spr(s) = spr_season(MAA, mat, weight, spawning, indage0, s, fecun, pzbm, nas);
    rec_c(N, spawning(s), nas, indage0);
    for(int a=0; a<asmax; a++){
      N(a) = N(a) * exp(-ZAA(a));
    }
    age_c(N, nas, indage0);
  }

  // search interval: R0 * exp(-30) to R0 * exp(30)
  double scale = R0;
  if(!(scale > 0)) scale = 1.0;

  double Rsum = 0.0;
  double wsum = 0.0;
  for(int s=0; s<ns; s++){
    if(!(spawning(s) > 0)) continue;
    wsum += spawning(s);
    if(!(phi(s) > 0)) continue;   // no spawners: no recruitment
    double lo = log(scale) - 30.0;
    double hi = log(scale) + 30.0;
    double qlo = srfun(SR, exp(lo) * phi(s), spr(s), R0, h, bp, recBeta, recGamma, recAlpha) / exp(lo) - 1.0;
    double qhi = srfun(SR, exp(hi) * phi(s), spr(s), R0, h, bp, recBeta, recGamma, recAlpha) / exp(hi) - 1.0;
    double Rs = 0.0;
    if(!(qlo > 0)){
      Rs = 0.0;                    // stock cannot replace itself
    }else if(qhi > 0){
      Rs = exp(hi);
    }else{
      for(int it=0; it<200; it++){
        double mid = 0.5 * (lo + hi);
        double qmid = srfun(SR, exp(mid) * phi(s), spr(s), R0, h, bp, recBeta, recGamma, recAlpha) / exp(mid) - 1.0;
        if(qmid > 0) lo = mid; else hi = mid;
        if(hi - lo < 1e-14) break;
      }
      Rs = exp(0.5 * (lo + hi));
    }
    Rsum += spawning(s) * Rs;
  }
  if(!(wsum > 0)) return 0.0;
  return Rsum / wsum;
}


//' @name sim_pop
//'
//' @title Simulate an age-based population
//'
//' @description `sim_pop()` simulates the population of `dat` under a
//'   constant fishing mortality for `set$refYears` years, with the noise in
//'   `set$errs`. It is the fast C++ engine of the equilibrium simulations of
//'   [est_ref_levels()] and [est_productivity()], which optimise its yield
//'   over `logFM`. Only the first element of `dat$Msel` and `dat$sel` is
//'   used; time-varying stocks are handled per year by the caller.
//'
//' @param logFM Log of the annual fishing mortality.
//' @param dat Data list, see [check_dat()].
//' @param set Settings list, see [check_set()], with the noise of the
//'   simulation in `set$errs`.
//' @param out `1` returns the mean or median (`set$refMethod`) surplus
//'   production (the yield at equilibrium) over the last `set$refYearsMSY`
//'   years; `0` a list with the annual catch
//'   (`CW`), total, exploitable and spawning biomass (`TSB`, `ESB`, `SSB`),
//'   surplus production (`SP`), spawning potential ratio (`SPR`),
//'   recruitment (`rec`), spawning output (`SSB2`), and the final numbers,
//'   maturity and weight per age-season group (`NAAS`, `maty`, `weighty`).
//'
//' @return See `out`.
//'
//' @export


// [[Rcpp::export]]
List sim_pop(double logFM, List dat, List set, int out) {

  double FM = exp(logFM);

  // Import
  int ny = as<int>(set["refYears"]);
  int ns = as<int>(dat["ns"]);
  int amax = as<int>(dat["amax"]);
  amax = amax + 1;
  // age-season groups of one growth-type group (nas) and of all (asmax)
  int nas = amax * ns;
  int asmax = as<IntegerVector>(dat["as2a"]).size();
  double R0 = as<double>(dat["R0"]);
  double h = as<double>(dat["h"]);
  double bp = as<double>(dat["bp"]);
  double recBeta = as<double>(dat["recBeta"]);
  double recGamma = as<double>(dat["recGamma"]);
  double recAlpha = dat.containsElementNamed("recAlpha") ?
    as<double>(dat["recAlpha"]) : 0.0;
  std::string SR = as<std::string>(dat["SR"]);
  double pzbm = as<double>(dat["pzbm"]);
  double maxF = as<double>(set["maxF"]);
  std::string refmethod = as<std::string>(set["refMethod"]);
  // at most the simulated years after the first (SP(0) is not defined), as
  // in check_set(): Rcpp's tail() does not clamp n and would read before the
  // start of SP if refYearsMSY >= refYears
  int nyrefmsy = std::max(1, std::min(as<int>(set["refYearsMSY"]), ny - 1));
  NumericVector weight = as<NumericVector>(dat["weight"]);
  NumericVector weightF = as<NumericVector>(dat["weightF"]);
  NumericMatrix M = as<NumericMatrix>(dat["M"]);
  List MselList = as<List>(dat["Msel"]);
  List selList = as<List>(dat["sel"]);
  IntegerVector s1vec = as<IntegerVector>(dat["s1vec"]);
  // maturity in the spawning biomass: the biomass-weighted maturity matw
  // (see check_dat()), or the proportion mature for lists without it
  NumericVector mat = dat.containsElementNamed("matw") ?
    as<NumericVector>(dat["matw"]) : as<NumericVector>(dat["mat"]);
  // relative fecundity per unit of mature biomass (see check_dat()); a single
  // value is recycled
  NumericVector fecin = dat.containsElementNamed("fecun") ?
    as<NumericVector>(dat["fecun"]) : NumericVector::create(1.0);
  NumericVector fec(asmax);
  for(int a=0; a<asmax; a++) fec(a) = fecin(fecin.size() == 1 ? 0 : a);
  NumericVector initN = as<NumericVector>(dat["initN"]);
  int sptype = as<int>(set["spType"]);
  NumericVector spawning = as<NumericVector>(dat["spawning"]);
  int recordLast = as<int>(set["recordLast"]);
  // temporary entries
  // int tvm = as<int>(set["tvm"]);
  // int tvmsel = as<int>(set["tvmsel"]);
  // int tvsel = as<int>(set["tvsel"]);
  // still to figure out
  IntegerVector as2a = as<IntegerVector>(dat["as2a"]);
  IntegerVector as2s = as<IntegerVector>(dat["as2s"]);
  // calendar season of each age-season group (the columns of M); data lists
  // from before dat$as2c: the season since spawning
  IntegerVector as2c = dat.containsElementNamed("as2c") ?
    as<IntegerVector>(dat["as2c"]) : as2s;
  int indage0 = as<int>(dat["indage0"]);
  // relative F per calendar season (dat$Fseason, mean 1, see check_dat());
  // data lists without it: equal F in all seasons
  NumericVector fseason = dat.containsElementNamed("Fseason") ?
    as<NumericVector>(dat["Fseason"]) : NumericVector(ns, 1.0);
  if(fseason.size() != ns) stop("dat$Fseason has to have one value per season.");
  NumericVector fsea(asmax);
  for(int a=0; a<asmax; a++) fsea(a) = fseason(as2c(a)-1);

  // Containers
  NumericVector Bage (asmax);
  NumericVector SSBage (asmax);
  NumericVector ESBage (asmax);
  NumericVector CAA (asmax);
  NumericVector NAAStmp (asmax);
  NumericVector FAA (asmax);
  NumericVector FAA0 (asmax);
  NumericVector F0 (asmax);
  NumericVector MAA0 (asmax);
  NumericVector MAA (asmax);
  NumericVector ZAA (asmax);
  NumericVector CW (ny);
  NumericVector SP (ny);
  NumericVector SSB2 (ny);
  NumericVector TSB (ny);
  NumericVector ESB (ny);
  NumericVector maty(asmax);
  NumericVector sely(asmax);
  NumericVector weighty(asmax);
  NumericVector weightFy(asmax);
  double rec = 0.0;
  double hy = 0.0;
  double R0y = 0.0;
  double Ctmp = 0.0;
  double fs = FM/ns;
  double SSB = 0.0;
  double SPR = 0.0;

  // errors
  List errs = as<List>(set["errs"]);
  List errsTime = as<List>(errs["time"]);
  NumericVector eTimeF = as<NumericVector>(errsTime["eF"]);
  NumericVector eTimeR = as<NumericVector>(errsTime["eR"]);
  NumericVector eTimeM = as<NumericVector>(errsTime["eM"]);
  NumericVector eTimeH = as<NumericVector>(errsTime["eH"]);
  NumericVector eTimeR0 = as<NumericVector>(errsTime["eR0"]);
  // of the parameters of the stock-recruitment function (1 if not given)
  NumericVector eTimeAlpha = errsTime.containsElementNamed("eAlpha") ?
    as<NumericVector>(errsTime["eAlpha"]) : NumericVector(ny, 1.0);
  NumericVector eTimeBeta = errsTime.containsElementNamed("eBeta") ?
    as<NumericVector>(errsTime["eBeta"]) : NumericVector(ny, 1.0);
  NumericVector eTimeMat = as<NumericVector>(errsTime["eMat"]);
  NumericVector eTimeSel = as<NumericVector>(errsTime["eSel"]);
  NumericVector eTimeW = as<NumericVector>(errsTime["eW"]);
  // process noise on the numbers at age (years x ages), only if there is any
  bool useN = errsTime.containsElementNamed("eN") && !Rf_isNull(errsTime["eN"]);
  NumericMatrix eTimeN = useN ? as<NumericMatrix>(errsTime["eN"]) : NumericMatrix(0, 0);
  if(useN && (eTimeN.nrow() < ny || eTimeN.ncol() != amax))
    stop("set$errs$time$eN needs one row per simulated year and one column per age.");
  //  NumericVector eImp = as<NumericVector>(set["eImp"]);
  List errsRep = as<List>(errs["rep"]);
  double eRepF = as<double>(errsRep["eF"]);
  double eRepR = as<double>(errsRep["eR"]);
  double eRepM = as<double>(errsRep["eM"]);
  double eRepH = as<double>(errsRep["eH"]);
  double eRepR0 = as<double>(errsRep["eR0"]);
  double eRepAlpha = errsRep.containsElementNamed("eAlpha") ?
    as<double>(errsRep["eAlpha"]) : 1.0;
  double eRepBeta = errsRep.containsElementNamed("eBeta") ?
    as<double>(errsRep["eBeta"]) : 1.0;
  double eRepMat = as<double>(errsRep["eMat"]);
  double eRepSel = as<double>(errsRep["eSel"]);
  double eRepW = as<double>(errsRep["eW"]);


  // Initialise
  std::fill( CW.begin(), CW.end(), 0);
  std::fill( SP.begin(), SP.end(), 0);
  std::fill( SSB2.begin(), SSB2.end(), 0);
  std::fill( TSB.begin(), TSB.end(), 0);
  std::fill( ESB.begin(), ESB.end(), 0);
  std::fill( F0.begin(), F0.end(), 0);
  // NumericMatrix Msel = as<NumericMatrix>(MselList[tvmsel-1]);
  // NumericMatrix sel = as<NumericMatrix>(selList[tvsel-1]);
  NumericVector Msel = as<NumericVector>(MselList[0]);
  NumericVector sel = as<NumericVector>(selList[0]);

  for(int a=0; a<asmax; a++){
    //    MAA0(a) = M(tvm-1,as2s(a)) * Msel(as2a(a),as2s(a));
    MAA0(a) = M(0,as2c(a)-1) * Msel(a);
    //     for(int a=0; a<asmax; a++) MAA(a,_) = Mtmp(a,_) * M[Rcpp::Range(s1vec(y), s1vec(y)+ns-1)];
    FAA0(a) = fs * fsea(a) * sel(a);
  }

  // for(int a=0; a<asmax; a++){
  //   std::cout << "MAA0(" << a << "): " << MAA0(a) << std::endl;
  // }

  // for(int a=0; a<asmax; a++){
  //   std::cout << "FAA(" << a << "): " << FAA(a) << std::endl;
  // }

  double eMeanM = 0.0;
  double eMeanF = 0.0;
  double eMeanR = 0.0;
  double eMeanR0 = 0.0;
  for(int y=0; y<ny; y++){
    eMeanM += eTimeM(0) * eRepM;
    eMeanF += eTimeF(0) * eRepF;
    eMeanR += eTimeR(0) * eRepR;
    eMeanR0 += eTimeR0(0) * eRepR0;
  }
  eMeanM /= ny;
  eMeanF /= ny;
  eMeanR /= ny;
  eMeanR0 /= ny;

  // Start at the equilibrium under F for this replicate (between-replicate
  // errors, no temporal errors). Starting at the unfished recruitment R0
  // instead converged so slowly with a stock-recruitment relationship that
  // the long-term means were still biased after several hundred years.
  NumericVector MAAe = MAA0 * eRepM;
  NumericVector FAAe(asmax);
  NumericVector mate(asmax);
  NumericVector weighte(asmax);
  for(int a=0; a<asmax; a++){
    FAAe(a) = fs * fsea(a) * sel(a) * eRepSel;
    mate(a) = mat(a) * eRepMat * fec(a);  // spawning output per unit biomass
    weighte(a) = weight(a) * eRepW;
  }
  double Req = eq_rec_cpp(MAAe, FAAe, mate, weighte, pzbm, spawning, indage0, SR,
                     R0 * eRepR0, h * eRepH, bp, recBeta * eRepBeta, recGamma, nas,
                     recAlpha * eRepAlpha);
  NumericVector NAAS = init_dist(MAAe, FAAe, Req, spawning, indage0, nas);

  // for(int a=0; a<asmax; a++){
  //   std::cout << "NAAS(" << a << "): " << NAAS(a) << std::endl;
  // }

  NumericVector recvec(ny);
  NumericVector SSB2vec(ny);
  NumericVector SPRvec(ny);

  // Years
  for(int y=0; y<ny; y++){
    // Adding noise
    hy = h * eTimeH(y) * eRepH;
    R0y = R0 * eTimeR0(y) * eRepR0;
    for(int a=0; a<asmax; a++){
      maty(a) = mat(a) * eTimeMat(y) * eRepMat;
      sely(a) = sel(a) * eTimeSel(y) * eRepSel;
      FAA(a) = fs * fsea(a) * sely(a); // * eTimeF(y) * eRepF;
      weighty(a) = weight(a) * eTimeW(y) * eRepW;
      weightFy(a) = weightF(a) * eTimeW(y) * eRepW;
    }
    MAA = MAA0 * eTimeM(y) * eRepM;
    ZAA = MAA + FAA;

    // process noise on the numbers at age, at the start of the year (as in
    // init_pop())
    if(useN){
      for(int a=0; a<asmax; a++) NAAS(a) = NAAS(a) * eTimeN(y, as2a(a)-1);
    }

    // Seasons
    for(int s=0; s<ns; s++){

      if(s == 0 && recordLast == 0){
        for(int a=0; a<asmax; a++){
          // biomasses
          Bage(a) = NAAS(a) * weighty(a);
          SSBage(a) = Bage(a) * maty(a) * exp(-pzbm * ZAA(a));
          ESBage(a) = Bage(a) * sely(a);
          TSB(y) += Bage(a);
          SSB2(y) += SSBage(a);
          ESB(y) += ESBage(a);
        }
      }

      // Recruitment
      SSB = 0.0;
      for(int a=0; a<asmax; a++){
        SSB += NAAS(a) * maty(a) * fec(a) * weighty(a) * exp(-pzbm * ZAA(a));
      }
      SSB2vec(y) = SSB;
      //    std::cout << "SSB(" << s << "): " << SSB << std::endl;
      // SR
      if(SR == "bevholt"){
        double R0t = R0y * eTimeR0(y) * eRepR0;
        NAAStmp = init_dist(MAA, F0, R0t, spawning, indage0, nas);
        // the season loop up to the start of season s, with the recruits
        // of the earlier spawning seasons (as get_ssb0() in R)
        for(int k=0; k<s; k++){
          rec_c(NAAStmp, R0t * spawning(k), nas, indage0);
          for(int a=0; a<asmax; a++){
            NAAStmp(a) = NAAStmp(a) * exp(-MAA(a));
          }
          age_c(NAAStmp, nas, indage0);
        }
        SPR = 0.0;
        for(int a=0; a<asmax; a++){
          SPR += NAAStmp(a) * maty(a) * weighty(a) * fec(a) *
            exp(-pzbm * MAA(a));
        }
        SPR /= (R0y * eTimeR0(y) * eRepR0);
        SPRvec(y) = SPR;
      }
      rec = srfun(SR, SSB, SPR, R0y, hy, bp, recBeta * eTimeBeta(y) * eRepBeta,
                  recGamma, recAlpha * eTimeAlpha(y) * eRepAlpha);
      double recs = rec * spawning(s) * eTimeR(y) * eRepR;
      rec_c(NAAS, recs, nas, indage0);
      recvec(y) = recs;

      // for(int a=0; a<asmax; a++){
      //    std::cout << "NAAS("<< a <<"," << s << ","<< y << "): " << NAAS(a) << std::endl;
      // }

      // Catches
      CAA = FAA/ZAA * NAAS * (1 - exp(-ZAA));
      Ctmp = 0.0;
      for(int a=0; a<asmax; a++){
        Ctmp += CAA(a) * weightFy(a);
      }
      // std::cout << "Ctmp(" << s << "): " << Ctmp << std::endl;
      CW(y) += Ctmp;

      // Exponential decay
      for(int a=0; a<asmax; a++){
        NAAS(a) = NAAS(a) * exp(-ZAA(a));
      }
      if(s == (ns-1) && recordLast == 1){
        for(int a=0; a<asmax; a++){
          // biomasses
          Bage(a) = NAAS(a) * weighty(a);
          SSBage(a) = Bage(a) * maty(a) * exp(-pzbm * ZAA(a));
          ESBage(a) = Bage(a) * sely(a);
          TSB(y) += Bage(a);
          SSB2(y) += SSBage(a);
          ESB(y) += ESBage(a);
        }
      }
      age_c(NAAS, nas, indage0);
    }
  }

  if(sptype == 0){
    for(int y=1; y<ny; y++){
      SP(y) = TSB(y) - TSB(y-1) + CW(y);  // SP(y) = TSB(y+1) - TSB(y) + CW(y);  // if TSB in first season
    }
  }else if(sptype == 1){
    for(int y=1; y<ny; y++){
      SP(y) = ESB(y) - ESB(y-1) + CW(y);
    }
  }

  List res;
  double tmp=0.0;
  if(out == 0){
    res["CW"] = CW;
    res["TSB"] = TSB;
    res["SP"] = SP;
    res["ESB"] = ESB;
    res["SSB"] = SSB2;
    res["SPR"] = SPRvec;
    res["rec"] = recvec;
    res["SSB2"] = SSB2vec;
    res["NAAS"] = NAAS;
    res["maty"] = maty;
    res["weighty"] = weighty;
  }else if(out == 1){
    // median SP over last 50 years (or mean)
    NumericVector sp2 = tail(SP, nyrefmsy);
    if(refmethod == "mean"){
      tmp = mean(sp2);
    }else if(refmethod == "median"){
      tmp = median(sp2);
    }
    res = tmp;
    // res = SP(ny-2);
  }

  return res;
}
