// MEASUREMENT ONLY: block timers used to compare the ALPS and the original CT-AUX codes.
// The time between two calls of block_timers::mark() goes to the block that was
// current. Compile with -DCTAUX_BLOCK_TIMERS to switch the marks on; the time of the
// whole sampling loop is always reported.
#pragma once
#include <chrono>
#include <cstdio>
#include <vector>
#include <mpi.h>
namespace block_timers {
enum block { other, updates, flips, from_zero, g1_calc, g1_store, g2_nfft, g4_wick, g4_store, g2_store, n_blocks };
inline const char *name(int b){
  static const char *n[]={"other","insert_remove","spin_flips","recompute_from_zero","one_particle_calc","one_particle_store",
                          "fourpoint_nfft","fourpoint_wick","fourpoint_store_G4","fourpoint_store_g2"};
  return n[b];
}
typedef std::chrono::steady_clock clock_type;
struct state { double t[n_blocks]; long marks; int current; clock_type::time_point last; };
inline state &s(){ static state x={{0.},0,other,clock_type::now()}; return x; }
inline void reset(){ state &x=s(); for(int i=0;i<n_blocks;++i) x.t[i]=0.; x.marks=0; x.current=other; x.last=clock_type::now(); }
inline void force_mark(int b){ state &x=s(); clock_type::time_point n=clock_type::now(); x.t[x.current]+=std::chrono::duration<double>(n-x.last).count(); x.last=n; x.current=b; ++x.marks; }
#ifdef CTAUX_BLOCK_TIMERS
inline void mark(int b){ force_mark(b); }
#else
inline void mark(int){}
#endif
/// prints the mean over the ranks of each block, and the loop time of the slowest rank
inline void report(unsigned long samples){
  force_mark(other);
  int rank,size; MPI_Comm_rank(MPI_COMM_WORLD,&rank); MPI_Comm_size(MPI_COMM_WORLD,&size);
  double sum=0.; for(int i=0;i<n_blocks;++i) sum+=s().t[i];
  double mean[n_blocks], loop_max, loop_mean;
  MPI_Reduce(s().t,mean,n_blocks,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
  MPI_Reduce(&sum,&loop_max,1,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
  MPI_Reduce(&sum,&loop_mean,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
  if(rank) return;
  std::printf("BENCH samples_per_rank %lu ranks %d loop_max_s %.6f loop_mean_s %.6f marks %ld\n",samples,size,loop_max,loop_mean/size,s().marks);
  for(int i=0;i<n_blocks;++i) std::printf("BENCH block %s %.6f\n",name(i),mean[i]/size);
  std::fflush(stdout);
}
}
