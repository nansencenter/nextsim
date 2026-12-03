/*!\file Zone.h
 * \brief rectangles of the integer plane in which threads change a mesh concurrently
 */

#ifndef _BAMG_ZONE_H_
#define _BAMG_ZONE_H_

#include "./BamgVertex.h"
#include "./Triangle.h"

namespace bamg {

	/*A thread working in a zone changes only the triangles that the zone owns
	 * (those with their three vertices in it) and, across the edges of those,
	 * the adjacency of their neighbors. If zones do not overlap, threads can
	 * then work in them concurrently: a triangle with two vertices in a zone is
	 * changed by the thread of that zone only, which may therefore read it.
	 * Vertex coordinates do not change. See Mesh::InsertNewPoints.*/
	struct Zone{
		Icoor1 imin,imax,jmin,jmax; // bounds, inclusive

		bool Contains(const I2& p) const{
			return p.x>=imin && p.x<=imax && p.y>=jmin && p.y<=jmax;
		}
		bool Contains(const I2& p,Icoor1 hi,Icoor1 hj) const{ // box p+-(hi,hj)
			return (long)p.x-hi>=imin && (long)p.x+hi<=imax && (long)p.y-hj>=jmin && (long)p.y+hj<=jmax;
		}
		bool Contains(const BamgVertex* v) const{
			return v && Contains(v->i);
		}
		bool Owns(const Triangle* t) const{
			return Contains((*t)(0)) && Contains((*t)(1)) && Contains((*t)(2));
		}
	};
}
#endif
