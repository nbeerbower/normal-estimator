#ifndef POINT_H
#define POINT_H

#include <math.h>

namespace estimator {

	class Point {
	public:
		Point() : x(0.0f), y(0.0f), z(0.0f) {}
		Point(float x, float y, float z) : x(x), y(y), z(z) {}

		float x, y, z;

		void flipSign() {
			x *= -1;
			y *= -1;
			z *= -1;
		}

		void add(estimator::Point p) {
			x += p.x;
			y += p.y;
			z += p.z;
		}

		void multiply(float scalar) {
			x *= scalar;
			y *= scalar;
			z *= scalar;
		}

		float dot(estimator::Point p) const {
			return (x * p.x) + (y * p.y) + (z * p.z);
		}

		void normalize() {
			float len = sqrt((x * x) + (y * y) + (z * z));
			if (len > 0.0f) {
				x /= len;
				y /= len;
				z /= len;
			}
		}
	};

}

#endif
