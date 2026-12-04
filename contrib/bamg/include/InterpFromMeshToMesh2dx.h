/*!\file:  InterpFromMeshToMesh2dx.h
 * \brief header file for Bamg module
 */

#ifndef _INTERPFROMMESHTOMESH2DX_H
#define _INTERPFROMMESHTOMESH2DX_H

//#include "../../classes/classes.h"
#include "./Options.h"
#include <omp.h>

int InterpFromMeshToMesh2dx(double** pdata_interp,int* index_data,double* x_data,double* y_data,int nods_data,int nels_data,
                            double* data,int M_data,int N_data,double* x_interp,double* y_interp,int N_interp,bool isdefault=false, double defaultvalue=1e-24,
                            int nthreads=1 /*Options* options*/);
/* nthreads: threads used for the loop over the output points (0: all CPUs).
 * The result does not depend on it. */

namespace bamg { class Mesh; }

/* The mesh to interpolate from, built once so that several interpolations from
 * the same mesh (e.g. elements and nodes at a regrid) share it. Interpolating
 * with it gives exactly the same result as passing the arrays it was built
 * from to InterpFromMeshToMesh2dx. */
class InterpFromMesh
{
public:
    InterpFromMesh(int* index_data,double* x_data,double* y_data,int nods_data,int nels_data);
    ~InterpFromMesh();
    InterpFromMesh(InterpFromMesh const&) = delete;
    InterpFromMesh& operator=(InterpFromMesh const&) = delete;

    bamg::Mesh* Th;
    long* reft;         // reference number of each triangle (subdomains)
    int nods, nels;
    double xmin,xmax,ymin,ymax;
};

int InterpFromMeshToMesh2dx(double** pdata_interp,InterpFromMesh const& mesh,
                            double* data,int M_data,int N_data,double* x_interp,double* y_interp,int N_interp,bool isdefault=false, double defaultvalue=1e-24,
                            int nthreads=1);

#endif
