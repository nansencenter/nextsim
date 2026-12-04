/*!\file InterpFromMeshToMesh2dx
 */

#include "./InterpFromMeshToMesh2dx.h"

#include "./Mesh.h"
#include "./shared.h"
#include "./typedefs.h"
#include "./Parallel.h"
//#include "../../toolkits/toolkits.h"
//#include "../../classes/classes.h"
//#include "../../bamg/bamgobjects.h"

using namespace bamg;
using namespace std;

InterpFromMesh::InterpFromMesh(int* index_data,double* x_data,double* y_data,int nods_data,int nels_data)
    : nods(nods_data), nels(nels_data)
{
    /*read background mesh*/
    Th=new Mesh(index_data,x_data,y_data,nods_data,nels_data);

    /*Get reference number (for subdomains)*/
    reft = xNew<long>(Th->nbt);
    Th->TriangleReferenceList(reft);
    Th->CreateSingleVertexToTriangleConnectivity();

    /*Get domain boundaries*/
    xmin=x_data[0]; ymin=y_data[0];
    xmax=x_data[0]; ymax=y_data[0];
    for(int i=1;i<nods_data;i++)
    {
        if(x_data[i]<xmin) xmin=x_data[i];
        if(x_data[i]>xmax) xmax=x_data[i];
        if(y_data[i]<ymin) ymin=y_data[i];
        if(y_data[i]>ymax) ymax=y_data[i];
    }
}

InterpFromMesh::~InterpFromMesh()
{
    delete Th;
    xDelete<long>(reft);
}

int InterpFromMeshToMesh2dx(double** pdata_interp,
      int* index_data,double* x_data,double* y_data,
      int nods_data,int nels_data,
      double* data,int M_data,int N_data,
      double* x_interp,double* y_interp,int N_interp,
      bool isdefault, double defaultvalue, int nthreads /*Options* options*/)
{
    InterpFromMesh mesh(index_data,x_data,y_data,nods_data,nels_data);
    return InterpFromMeshToMesh2dx(pdata_interp,mesh,data,M_data,N_data,
            x_interp,y_interp,N_interp,isdefault,defaultvalue,nthreads);
}

int InterpFromMeshToMesh2dx(double** pdata_interp,InterpFromMesh const& mesh,
      double* data,int M_data,int N_data,
      double* x_interp,double* y_interp,int N_interp,
      bool isdefault, double defaultvalue, int nthreads)
{

    /*Output*/
    double* data_interp=NULL;

    /*Intermediary*/
    Mesh* const Th=mesh.Th;
    long const* const reft=mesh.reft;
    int const nods_data=mesh.nods;
    int const nels_data=mesh.nels;
    double const xmin=mesh.xmin, xmax=mesh.xmax, ymin=mesh.ymin, ymax=mesh.ymax;
    //bool   isdefault;
    //double defaultvalue;

    /*Checks*/
   if (M_data!=nods_data && M_data!=nels_data)
   {
        _error_("data provided should have either " << nods_data << " or " << nels_data << " lines (not " << M_data << ")");
    }

#if 0
    /*Get default*/
    if(options->GetOption("default")){
        isdefault=true;
        options->Get(&defaultvalue,"default");
    }
    else{
        isdefault=false;
    }
#endif

    /*Initialize output*/
    data_interp=xNew<double>(N_interp*N_data);

    /*Loop over output nodes, in parallel: each point is located and
     * interpolated independently. The random turns of the point location are
     * drawn from a generator seeded with the point's index (not rand()), so
     * the result does not depend on the number of threads.*/
    ParallelFor(N_interp,nthreads,1024,[&](int,long begin,long end){
    for (long i=begin; i < end; ++i)
    {
        int    j;
        int    it;
        int    i0,i1,i2;
        double areacoord[3];
        double aa,bb;
        Icoor2 dete[3];
        unsigned long long rng=static_cast<unsigned long long>(i);

        if(isdefault)
        {
            if(x_interp[i]<xmin || x_interp[i]>xmax || y_interp[i]<ymin || y_interp[i]>ymax)
            {
                for(j=0;j<N_data;j++) data_interp[i*N_data+j]=defaultvalue;
                continue;
            }
        }

        /*Get current point coordinates*/
        R2 r;
        r.x=x_interp[i]; r.y=y_interp[i];
        I2 I=Th->R2ToI2(r);

        /*Find triangle holding r/I*/
        Triangle &tb=*Th->TriangleFindFromCoord(I,dete,NULL,&rng);

        /*point inside convex*/
        if (tb.det>0)
        {
            /*Area coordinates*/
            areacoord[0]= (double) dete[0]/tb.det;
            areacoord[1]= (double) dete[1]/tb.det;
            areacoord[2]= (double) dete[2]/tb.det;
            /*3 vertices of the triangle*/
            i0=Th->GetId(tb[0]);
            i1=Th->GetId(tb[1]);
            i2=Th->GetId(tb[2]);
            /*triangle number*/
            it=Th->GetId(tb);

            /*Inside convex but outside mesh*/
            if (reft[it]<0 && isdefault)
            {
                for(j=0;j<N_data;j++) data_interp[i*N_data+j]=defaultvalue;
                continue;
            }
        }
        //external point
        else{
            if(isdefault)
            {
                for(j=0;j<N_data;j++) data_interp[i*N_data+j]=defaultvalue;
                continue;
            }
            else
            {
                //Get closest adjacent triangle (inside the mesh)
                AdjacentTriangle ta=CloseBoundaryEdge(I,&tb,aa,bb).Adj();
                int k=ta;
                Triangle &tc=*(Triangle*)ta;
                //Area coordinate
                areacoord[VerticesOfTriangularEdge[k][1]] = aa;
                areacoord[VerticesOfTriangularEdge[k][0]] = bb;
                areacoord[OppositeVertex[k]] = 1 - aa -bb;
                //3 vertices of the triangle
                i0=Th->GetId(tc[0]);
                i1=Th->GetId(tc[1]);
                i2=Th->GetId(tc[2]);
                //triangle number
                it=Th->GetId(tc);
            }
        }

        if (M_data==nods_data)
        {
            for (j=0;j<N_data;j++)
            {
                data_interp[i*N_data+j]=areacoord[0]*data[N_data*i0+j]
                    +areacoord[1]*data[N_data*i1+j]
                    +areacoord[2]*data[N_data*i2+j];
            }
        }
        else{
         for (j=0;j<N_data;j++)
         {
            if (it<0 || it>=nels_data)
            {
                    _error_("Triangle number " << it << " not in [0 " << nels_data << "], report bug to developers");
                }
                data_interp[i*N_data+j]=data[N_data*it+j];
            }
        }
    }
    });

    /*return*/
    *pdata_interp=data_interp;
    return 1;
}
