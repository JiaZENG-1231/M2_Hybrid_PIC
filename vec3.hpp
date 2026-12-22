#pragma once

struct Vec3 {
    double x = 0, y = 0, z = 0;

    Vec3 operator+(const Vec3& b) const {
        return {x+b.x, y+b.y, z+b.z};
    }

    Vec3 operator-(const Vec3& b) const {
        return {x-b.x, y-b.y, z-b.z};
    }

    Vec3 operator*(double a) const {
        return {a*x, a*y, a*z};
    }

    double norm2() const {
        return x*x + y*y + z*z;
    }
};

inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {
        a.y*b.z - a.z*b.y,
        a.z*b.x - a.x*b.z,
        a.x*b.y - a.y*b.x
    };
}
