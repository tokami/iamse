
#include <iostream>
#include <Rcpp.h>

using namespace Rcpp;

// [[Rcpp::export]]
NumericVector initdist(NumericVector MAA, NumericVector FAA, double R0, NumericVector spawning, int indage0){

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
    NAA(indage0,s) = R0 * spawning(s);
    for(int a=(indage0+1); a<asmax; a++){
      NAA(a,s) = NAA(a-1,s) * exp(-ZAA(a-1));
    }
  }
  // only keep age groups present relative to end of year (last season)
  int ind = 0;
  for(int s=0; s<ns; s++){
    int j=ns-s+indage0;  // differs to R as s=[0,ns-1], ns-1, and indage0-1
    while(j < asmax){
      NAA2(j,s) = NAA(j,s);
      j += ns;
      if(j == (asmax-1)) ind = s;
    }
  }
  // Distance to season which fills last age class
  NumericVector indx(ns);
  if(ind > 0){
    for(int i=0; i<ind; i++){
      indx(i) = ind - i;
    }
  }
  if(ind < ns){
    for(int i=(ind+1); i<ns; i++){
      indx(i) = ns + ind - i;
    }
  }
  // keep last age group for every season
  for(int s=0; s<ns; s++){
    if(NAA2(asmax-1,s) == 0){
      NAA2(asmax-1,s) = NAA(asmax-1,s) * exp(-indx(s) * ZAA(asmax-1));
    }
  }
  // plusgroup correction
  for(int s=0; s<ns; s++){
    NAA2(asmax-1,s) = NAA2(asmax-1,s) / (1 - exp(-ns*ZAA(asmax-1)));
  }
  // combine seasons
  for(int a=0; a<asmax; a++){
    for(int s=0; s<ns; s++){
      NAAS(a) += NAA2(a,s);
    }
  }
  // remove recruits
  NAAS(indage0) = 0;

  return NAAS;

}


//' @name simpop
//'
//' @title Simulate an age-based population
//'
//' @details Simulate a pop
//'
//' @param logF fishing mortality
//' @param dat List with species data
//' @param set List with MSE settings
//' @param tvy year index for all time-variant (tv) processes (so far: Msel, Ms, sel)
//' @param opt If 1 the function returns the yield in the last year,
//' if 2 the function returns a list with yield, TSB, SSB, and ESB over
//' the whole simulation period.
//'
//' @export


// [[Rcpp::export]]
List simpop(double logFM, List dat, List set, int out) {

  double FM = exp(logFM);

  // Import
  int ny = as<int>(set["refYears"]);
  int ns = as<int>(dat["ns"]);
  int amax = as<int>(dat["amax"]);
  amax = amax + 1;
  int asmax = amax * ns;
  double fecun = as<double>(dat["fecun"]);
  double R0 = as<double>(dat["R0"]);
  double h = as<double>(dat["h"]);
  double bp = as<double>(dat["bp"]);
  double recBeta = as<double>(dat["recBeta"]);
  double recGamma = as<double>(dat["recGamma"]);
  std::string SR = as<std::string>(dat["SR"]);
  double pzbm = as<double>(dat["pzbm"]);
  double maxF = as<double>(set["maxF"]);
  std::string refmethod = as<std::string>(set["refMethod"]);
  int nyrefmsy = as<int>(set["refYearsMSY"]);
  NumericMatrix weight = as<NumericMatrix>(dat["weight"]);
  NumericMatrix weightF = as<NumericMatrix>(dat["weightF"]);
  NumericMatrix M = as<NumericMatrix>(dat["M"]);
  NumericMatrix FMmat = as<NumericMatrix>(dat["FM"]);
  List MselList = as<List>(dat["Msel"]);
  List selList = as<List>(dat["sel"]);
  IntegerVector s1vec = as<IntegerVector>(dat["s1vec"]);
  NumericMatrix mat = as<NumericMatrix>(dat["mat"]);
  NumericVector initN = as<NumericVector>(dat["initN"]);
  int sptype = as<int>(set["spType"]);
  NumericVector spawning = as<NumericVector>(dat["spawning"]);
  // temporary entries
  // int tvm = as<int>(set["tvm"]);
  // int tvmsel = as<int>(set["tvmsel"]);
  // int tvsel = as<int>(set["tvsel"]);
  // still to figure out
  IntegerVector as2a = as<IntegerVector>(dat["as2a"]) - 1;
  IntegerVector as2s = as<IntegerVector>(dat["as2s"]) - 1;
  int indage0 = as<int>(dat["indage0"]) - 1;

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
  NumericVector SP (ny);
  NumericVector CWy (ny);
  NumericMatrix CW (ny, ns);
  NumericMatrix SSB2 (ny, ns);
  NumericMatrix TSB (ny, ns);
  NumericMatrix ESB (ny, ns);
  NumericVector maty(asmax);
  NumericVector sely(asmax);
  NumericVector weighty(asmax);
  NumericVector weightFy(asmax);
  double rec = 0.0;
  double hy = 0.0;
  double R0y = 0.0;
  double Ctmp = 0.0;
  NumericVector iaFM (ns);
  // double maxFM = max(FMmat(FMmat.nrow()-1,_));
  double maxFM = 0.0;
  for(int s=0; s<ns; s++){
    maxFM += FMmat(FMmat.nrow()-1,s);
  }
  for(int s=0; s<ns; s++){
    iaFM(s) = FMmat(FMmat.nrow()-1,s) / maxFM;
//    std::cout << "iaFM(" << s << "): " << iaFM(s) << std::endl;
    if(NumericVector::is_na(iaFM(s))){
      iaFM(s) = 1;
    }
  }

  NumericVector fs = FM * iaFM;
  double SSB = 0.0;
  double SB0 = 0.0;

  // errors
  NumericVector eF = as<NumericVector>(set["eF"]);
  NumericVector eR = as<NumericVector>(set["eR"]);
  NumericVector eM = as<NumericVector>(set["eM"]);
  NumericVector eH = as<NumericVector>(set["eH"]);
  NumericVector eR0 = as<NumericVector>(set["eR0"]);
  NumericVector eMat = as<NumericVector>(set["eMat"]);
  NumericVector eSel = as<NumericVector>(set["eSel"]);
  NumericVector eW = as<NumericVector>(set["eW"]);
  //  NumericVector eImp = as<NumericVector>(set["eImp"]);


  // Initialise
//  std::fill( CW.begin(), CW.end(), 0);
//  std::fill( SP.begin(), SP.end(), 0);
  // std::fill( SSB2.begin(), SSB2.end(), 0);
  // std::fill( TSB.begin(), TSB.end(), 0);
  // std::fill( ESB.begin(), ESB.end(), 0);
//  std::fill( F0.begin(), F0.end(), 0);
  // NumericMatrix Msel = as<NumericMatrix>(MselList[tvmsel-1]);
  // NumericMatrix sel = as<NumericMatrix>(selList[tvsel-1]);
  NumericMatrix Msel = as<NumericMatrix>(MselList[0]);
  NumericMatrix sel = as<NumericMatrix>(selList[0]);


  for(int a=0; a<asmax; a++){
    //    MAA0(a) = M(tvm-1,as2s(a)) * Msel(as2a(a),as2s(a));
    MAA0(a) = M(0,as2s(a)) * Msel(as2a(a),as2s(a));
    //     for(int a=0; a<asmax; a++) MAA(a,_) = Mtmp(a,_) * M[Rcpp::Range(s1vec(y), s1vec(y)+ns-1)];
    FAA0(a) = fs(as2s(a)) * sel(as2a(a),as2s(a));
  }

  // for(int a=0; a<asmax; a++){
  //   std::cout << "MAA0(" << a << "): " << MAA0(a) << std::endl;
  // }

  // for(int a=0; a<asmax; a++){
  //   std::cout << "FAA(" << a << "): " << FAA(a) << std::endl;
  // }

  NumericVector NAAS = initdist(MAA0 * eM(0), FAA0 * eF(0), R0 * eR0(0), spawning, indage0);

  // for(int a=0; a<asmax; a++){
  //   std::cout << "NAAS(" << a << "): " << NAAS(a) << std::endl;
  // }

  // Years
  for(int y=0; y<ny; y++){
    // Adding noise
    hy = h * eH(y);
    R0y = R0 * eR0(y);
    for(int a=0; a<asmax; a++){
      maty(a) = mat(as2a(a),as2s(a)) * eMat(y);
      sely(a) = sel(as2a(a),as2s(a)) * eSel(y);
      FAA(a) = fs(as2s(a)) * eF(y) * sely(a);
      //      std::cout << "sely(" << a << "): " << sely(a) << std::endl;
      weighty(a) = weight(as2a(a),as2s(a)) * eW(y);
      weightFy(a) = weightF(as2a(a),as2s(a)) * eW(y);
    }
    MAA = MAA0 * eM(y);
    ZAA = MAA + FAA;


    // Seasons
    for(int s=0; s<ns; s++){

      // Recruitment
      // TODO: SSB account for t - indage0 for annual model?
      // maybe doesn't matter here, because no time series, just replicates?
      SSB = 0.0;
      for(int a=0; a<asmax; a++){
        SSB += NAAS(a) * maty(a) * weighty(a) * exp(-pzbm * ZAA(a)) * fecun;  // MAA
      }
      //      std::cout << "SSB(" << s << "): " << SSB << std::endl;
      // SR
      if(SR == "bevholt"){
        NAAStmp = initdist(MAA, F0, R0y, spawning, indage0);
        int s2 = s;
        while(s2 > 0){
          for(int a=0; a<asmax; a++){
            NAAStmp(a) = NAAStmp(a) * exp(-MAA(a));
          }
          NAAStmp(asmax-1) += NAAStmp(asmax-2);
          for(int a=(asmax-1); a>0; a--){
            NAAStmp(a) = NAAStmp(a-1);
          }
          s2 = s2 - 1;
        }
        SB0 = 0.0;
        for(int a=0; a<asmax; a++){
          SB0 += NAAStmp(a) * maty(a) * weighty(a) * fecun; // SB0(s) += NnatM(a,s) * maty(a,s) * weighty(a,s) * fecun;
        }
        if(SSB > SB0) SSB = SB0;
        rec = 4 * hy * R0y * SSB / (SB0 * (1-hy) + SSB * (5*hy-1));
      }else if(SR == "ricker"){
        rec = bp * SSB * exp(-recBeta * SSB);
      }else if(SR == "average"){
        rec = R0y;
      }else if(SR == "hockey-stick"){
        if(SSB > bp){
          rec = R0y;
        }else{
          rec = SSB * R0y/bp;
        }
      }else if(SR == "bent-hyperbola"){
        rec = recBeta * (SSB + sqrt(pow(bp,2) + pow(recGamma,2)/4) -
                         sqrt(pow(SSB-bp,2) + pow(recGamma,2)/4));
      }
      NAAS(indage0) = rec * spawning(s) * eR(y);

      // std::cout << "rec: " << rec << std::endl;

      // printing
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
      CW(y,s) = Ctmp;
      CWy(y) += Ctmp;


      // TODO: make this an option! whether to apply before or after recording
      // TODO: at the same: make option to use tail(,1) or mean() in refs.R for biomasses!
      // BEFORE it was HERE:
      // Exponential decay
      // for(int a=0; a<asmax; a++){
      //   NAAS(a) = NAAS(a) * exp(-ZAA(a));
      // }


//      if(s == (ns-1)){
        for(int a=0; a<asmax; a++){
          // biomasses
          Bage(a) = NAAS(a) * weighty(a);
          SSBage(a) = Bage(a) * maty(a) * exp(-pzbm * ZAA(a)) * fecun;
          ESBage(a) = Bage(a) * sely(a);
          TSB(y,s) += Bage(a);
          SSB2(y,s) += SSBage(a);
          ESB(y,s) += ESBage(a);
//        }
      }

      // Exponential decay
      for(int a=0; a<asmax; a++){
        NAAS(a) = NAAS(a) * exp(-ZAA(a));
      }

      // Continuous ageing
      NAAS(asmax-1) = NAAS(asmax-1) + NAAS(asmax-2);
      for(int a=(asmax-2); a>0; a--){
        NAAS(a) = NAAS(a-1);
      }
      NAAS(indage0) = 0;
    }
  }

  if(sptype == 0){
    for(int y=1; y<ny; y++){
      SP(y) = TSB(y,ns-1) - TSB(y-1,ns-1) + CWy(y);  // SP(y) = TSB(y+1) - TSB(y) + CW(y);  // if TSB in first season
    }
  }else if(sptype == 1){
    for(int y=1; y<ny; y++){
      SP(y) = ESB(y,ns-1) - ESB(y-1,ns-1) + CWy(y);
    }
  }

  List res;
  if(out == 0){
    res["CW"] = CW;
    res["CWy"] = CWy;
    res["TSB"] = TSB;
    res["SP"] = SP;
    res["ESB"] = ESB;
    res["SSB"] = SSB2;
  }else if(out == 1){
    // median SP over last 50 years (or mean)
    NumericVector sp2 = tail(SP, nyrefmsy);
    double tmp;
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
