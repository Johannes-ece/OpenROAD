#pragma once
#include <x86intrin.h>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <mutex>
namespace drt {
struct DrtProf {
  std::atomic<uint64_t> t[16]{}, n[16]{};
  std::atomic<uint64_t> searches{0};
  std::mutex m; FILE* csv=nullptr; int every=0; const char* dir=nullptr; int dumped=0;
  DrtProf(){ dir=getenv("DRT_SDUMP"); if(dir){ const char* e=getenv("DRT_SEVERY"); every=e?atoi(e):400; char b[512]; snprintf(b,512,"%s/searches.csv",dir); csv=fopen(b,"w"); } }
  ~DrtProf(){ if(!dir) return; char b[512]; snprintf(b,512,"%s/phases.txt",dir); FILE* f=fopen(b,"w"); static const char* nm[16]={"search","netInit","netEnd","gcNet","gcFull","workerInit","workerEnd","cleanup","routeNet","subPath","routeQueue","initGrid","initMazeCost","initGC","p14","p15"}; for(int i=0;i<16;i++) fprintf(f,"%s %.3f Gcyc %lu\n",nm[i],t[i].load()/1e9,n[i].load()); fclose(f); if(csv) fclose(csv);}
};
inline DrtProf g_drtprof;
struct ProfScope { int i; uint64_t s; ProfScope(int k):i(k),s(__rdtsc()){} ~ProfScope(){ g_drtprof.t[i]+=__rdtsc()-s; g_drtprof.n[i]++; } };
}
