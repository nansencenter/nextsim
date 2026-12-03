#ifndef _DIRECTIONO_H_
#define _DIRECTIONO_H_

#include "./typedefs.h"

namespace bamg {

	class Direction {
		private:
			/*dir^MaxICoor rather than dir, so that Direction() (no direction,
			 * dir==MaxICoor) is all zero bits: zero-filled memory then holds
			 * default-constructed vertices (see NewVertices in Mesh.cpp)*/
			Icoor1 xdir;

		public:
			//Methods
			Direction();
			Direction(Icoor1 i,Icoor1 j);
			int direction(Icoor1 i,Icoor1 j);
	};
}
#endif
