/*!\file:  Parallel.h
 * \brief minimal thread-parallel loop used to parallelize parts of BAMG
 */

#ifndef _BAMG_PARALLEL_H_
#define _BAMG_PARALLEL_H_

#include <algorithm>
#include <atomic>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace bamg {

	/*Number of threads for the nthreads option (0: the OpenMP thread count,
	 * OMP_NUM_THREADS; without OpenMP all hardware threads)*/
	inline int NumThreads(int nthreads){
		if(nthreads>0) return nthreads;
#ifdef _OPENMP
		return omp_get_max_threads();
#endif
		unsigned int n=std::thread::hardware_concurrency();
		return n>0 ? static_cast<int>(n) : 1;
	}

	/*Number of workers ParallelFor uses for n items in chunks of `chunk`*/
	inline int ParallelWorkers(long n,int nthreads,long chunk){
		long nchunks=(n+chunk-1)/chunk;
		return static_cast<int>(std::max(1L,std::min<long>(NumThreads(nthreads),nchunks)));
	}

	/*Call fn(worker,begin,end) on each chunk [begin,end)=[c*chunk,(c+1)*chunk)
	 * of [0,n), using ParallelWorkers(n,nthreads,chunk) threads including the
	 * calling one. Chunks are handed out dynamically, so fn must give the same
	 * result whichever worker runs a chunk; worker (in [0,ParallelWorkers))
	 * indexes per-worker scratch data. With one worker, chunks run in order.
	 * The first exception thrown by fn is rethrown here.
	 *
	 * Compiled with OpenMP, the workers are the threads of an OpenMP parallel
	 * region: the threads of the OpenMP pool the rest of the program uses, so
	 * none is started here, and OMP_PLACES/OMP_PROC_BIND place them. Without
	 * OpenMP, std::threads are started for each call.*/
	template <typename Fn>
	void ParallelFor(long n,int nthreads,long chunk,Fn fn){
		if(n<=0) return;
		const long nchunks =(n+chunk-1)/chunk;
		const int  nworkers=ParallelWorkers(n,nthreads,chunk);
		if(nworkers==1){
			for(long c=0;c<nchunks;c++) fn(0,c*chunk,std::min(n,(c+1)*chunk));
			return;
		}

		std::atomic<long>  next(0);
		std::atomic<bool>  failed(false);
		std::exception_ptr error;
		std::mutex         error_mutex;
		auto work=[&](int worker){
			try{
				for(long c=next++;c<nchunks && !failed;c=next++){
					fn(worker,c*chunk,std::min(n,(c+1)*chunk));
				}
			}
			catch(...){
				std::lock_guard<std::mutex> lock(error_mutex);
				if(!error) error=std::current_exception();
				failed=true;
			}
		};

#ifdef _OPENMP
		/*The team may have fewer threads than asked (e.g. inside another
		 * parallel region): the chunks are shared by whichever threads come*/
		#pragma omp parallel num_threads(nworkers)
		work(omp_get_thread_num());
#else
		std::vector<std::thread> threads;
		threads.reserve(nworkers-1);
		for(int w=1;w<nworkers;w++){
			try{ threads.emplace_back(work,w); }
			catch(...){ break; } // could not start a thread: the others do the work
		}
		work(0);
		for(size_t i=0;i<threads.size();i++) threads[i].join();
#endif
		if(error) std::rethrow_exception(error);
	}
}
#endif
