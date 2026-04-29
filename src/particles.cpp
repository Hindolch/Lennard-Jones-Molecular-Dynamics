#include <iostream>
#include <vector>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#include <ctime>

struct Vec3 {
    double x, y, z;

    Vec3() : x(0), y(0), z(0) {}
    Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}

    Vec3 operator+(const Vec3& other) const {
        return Vec3(x + other.x, y + other.y, z + other.z);
    }

    Vec3 operator-(const Vec3& other) const {
        return Vec3(x - other.x, y - other.y, z - other.z);
    }

    Vec3 operator*(double scalar) const {
        return Vec3(x * scalar, y * scalar, z * scalar);
    }

    Vec3& operator+=(const Vec3& other) {
        x += other.x;
        y += other.y;
        z += other.z;
        return *this;
    }

    Vec3& operator-=(const Vec3& other) {
        x -= other.x;
        y -= other.y;
        z -= other.z;
        return *this;
    }

    double length() const {
        return std::sqrt(x * x + y * y + z * z);
    }

    Vec3 normalize() const {
        double len = length();
        if (len < 1e-8) return Vec3(0, 0, 0);
        return Vec3(x / len, y / len, z / len);
    }
};

struct Particle {
    Vec3 position;
    Vec3 velocity;
    Vec3 force;
    double mass;

    Particle(const Vec3& pos, const Vec3& vel, double m)
        : position(pos), velocity(vel), force(), mass(m) {}
};

void integrateEuler(Particle& p, double dt) {
    Vec3 acceleration = p.force * (1.0 / p.mass);
    p.velocity += acceleration * dt;
    p.velocity = p.velocity * 0.999;
    p.position += p.velocity * dt;
}

void computeLJ(Particle& a, Particle& b) {
    Vec3 rVec = b.position - a.position;
    double r = rVec.length();

    if (r < 1e-6) return;
    if (r > 3.0) return; // cutoff radius

    // prevent extreme explosion if particles get too close
    if (r < 0.8) r = 0.8;

    Vec3 dir = rVec.normalize();

    const double epsilon = 1.0;
    const double sigma = 1.0;

    double sr = sigma / r;
    double sr6 = std::pow(sr, 6);
    double sr12 = sr6 * sr6;

    double magnitude = 24.0 * epsilon * (2.0 * sr12 - sr6) / r;

    Vec3 force = dir * magnitude;

    a.force += force;
    b.force -= force;
}

void handleBoundary(Particle& p, double boxSize) {
    const double damping = 0.9;

    if (p.position.x < 0.0) {
        p.position.x = 0.0;
        p.velocity.x *= -damping;
    }
    if (p.position.x > boxSize) {
        p.position.x = boxSize;
        p.velocity.x *= -damping;
    }

    if (p.position.y < 0.0) {
        p.position.y = 0.0;
        p.velocity.y *= -damping;
    }
    if (p.position.y > boxSize) {
        p.position.y = boxSize;
        p.velocity.y *= -damping;
    }
}

void computeAllForces(std::vector<Particle>& particles) {
    for (auto& p : particles) {
        p.force = Vec3(0.0, 0.0, 0.0);
    }

    for (size_t i = 0; i < particles.size(); ++i) {
        for (size_t j = i + 1; j < particles.size(); ++j) {
            computeLJ(particles[i], particles[j]);
        }
    }
}

void printParticle(const Particle& p, int index) {
    std::cout
        << "Particle " << index
        << " | Pos: ("
        << std::fixed << std::setprecision(3)
        << p.position.x << ", "
        << p.position.y << ", "
        << p.position.z << ")"
        << " | Vel: ("
        << p.velocity.x << ", "
        << p.velocity.y << ", "
        << p.velocity.z << ")\n";
}
int main() {
    std::vector<Particle> particles;
    std::srand(std::time(nullptr));

    const int N = 10;
    const double spacing = 1.2;
    const double randVel = 0.05;

    for (int i = 0; i < N; ++i) {
        double x = (i % 5) * spacing;
        double y = (i / 5) * spacing;

        particles.emplace_back(
            Vec3(x, y, 0.0),
            Vec3(
                (std::rand() / (double)RAND_MAX - 0.5) * randVel,
                (std::rand() / (double)RAND_MAX - 0.5) * randVel,
                0.0
            ),
            1.0
        );
    }

    const double dt = 0.001;
    const int steps = 500;
    const double boxSize = 6.0;

    for (int step = 0; step < steps; ++step) {
        computeAllForces(particles);

        for (auto& p : particles) {
            integrateEuler(p, dt);
            handleBoundary(p, boxSize);
        }

        if (step % 50 == 0) {
            std::cout << "\nStep " << step << "\n";
            for (size_t i = 0; i < particles.size(); ++i) {
                printParticle(particles[i], static_cast<int>(i));
            }
        }
    }

    return 0;
}