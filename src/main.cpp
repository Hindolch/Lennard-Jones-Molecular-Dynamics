#include <glad/glad.h>
#include <GLFW/glfw3.h>

#include <cmath>
#include <ctime>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <algorithm>

using namespace std;

struct Vec2 {
    double x = 0, y = 0;

    Vec2() = default;
    Vec2(double x_, double y_) : x(x_), y(y_) {}

    Vec2 operator+(Vec2 o) const { return {x + o.x, y + o.y}; }
    Vec2 operator-(Vec2 o) const { return {x - o.x, y - o.y}; }
    Vec2 operator*(double s) const { return {x * s, y * s}; }

    Vec2& operator+=(Vec2 o) {
        x += o.x;
        y += o.y;
        return *this;
    }

    Vec2& operator-=(Vec2 o) {
        x -= o.x;
        y -= o.y;
        return *this;
    }

    double dot(Vec2 o) const {
        return x * o.x + y * o.y;
    }

    double len2() const {
        return dot(*this);
    }
};

static constexpr int    N        = 700;
static constexpr double RHO      = 0.28;
static constexpr double BOX      = std::sqrt(N / RHO);
static constexpr double DT       = 0.003;
static constexpr double R_CUT    = 2.5;
static constexpr double R_CUT2   = R_CUT * R_CUT;
static constexpr double R_MIN2   = 0.6 * 0.6;
static constexpr double T_TARGET = 0.75;
static constexpr double EPSILON  = 1.0;

struct Particle {
    Vec2 pos, vel, frc;
    double spd2 = 0;
    int neighbors = 0;
};

inline double pbc(double dx) {
    if (dx > BOX * 0.5) return dx - BOX;
    if (dx < -BOX * 0.5) return dx + BOX;
    return dx;
}

inline void wrap(Particle& p) {
    if (p.pos.x < 0) p.pos.x += BOX;
    if (p.pos.x > BOX) p.pos.x -= BOX;
    if (p.pos.y < 0) p.pos.y += BOX;
    if (p.pos.y > BOX) p.pos.y -= BOX;
}

void computeForces(vector<Particle>& ps) {
    for (auto& p : ps) {
        p.frc = {};
        p.neighbors = 0;
    }

    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            double dx = pbc(ps[j].pos.x - ps[i].pos.x);
            double dy = pbc(ps[j].pos.y - ps[i].pos.y);
            double r2 = dx * dx + dy * dy;

            if (r2 >= R_CUT2) continue;
            if (r2 < R_MIN2) r2 = R_MIN2;

            double r2i = 1.0 / r2;
            double r6i = r2i * r2i * r2i;
            double r12i = r6i * r6i;

            double fmag = 48.0 * EPSILON * (r12i - 0.5 * r6i) * r2i;

            ps[i].frc.x += fmag * dx;
            ps[i].frc.y += fmag * dy;
            ps[j].frc.x -= fmag * dx;
            ps[j].frc.y -= fmag * dy;

            ps[i].neighbors++;
            ps[j].neighbors++;
        }
    }
}

void halfKick(vector<Particle>& ps, double dt) {
    for (auto& p : ps) {
        p.vel += p.frc * (dt * 0.5);
    }
}

void drift(vector<Particle>& ps, double dt) {
    for (auto& p : ps) {
        p.pos += p.vel * dt;
        wrap(p);
    }
}

void thermostat(vector<Particle>& ps) {
    double ke = 0.0;

    for (auto& p : ps) {
        ke += p.vel.len2();
    }

    double T = ke / (2.0 * N);

    if (T < 1e-12) return;

    double lam = sqrt(T_TARGET / T);

    for (auto& p : ps) {
        p.vel.x *= lam;
        p.vel.y *= lam;
    }
}

void cacheSpeed(vector<Particle>& ps) {
    for (auto& p : ps) {
        p.spd2 = p.vel.len2();
    }
}

struct Col {
    float r, g, b, a;
};

Col toColor(double spd2, double p90spd, int neighbors, int maxNeighbors) {
    double tSpeed = sqrt(spd2 / (p90spd + 1e-10));
    tSpeed = min(tSpeed, 1.0);

    double tDense = (double)neighbors / (double)(maxNeighbors + 1);
    tDense = min(tDense, 1.0);

    double t = 0.55 * tDense + 0.45 * tSpeed;
    t = min(t, 1.0);

    static const float S[7][3] = {
        {0.00f, 0.05f, 0.30f},
        {0.00f, 0.60f, 1.00f},
        {0.20f, 0.00f, 0.80f},
        {0.80f, 0.00f, 0.80f},
        {1.00f, 0.20f, 0.20f},
        {1.00f, 0.80f, 0.20f},
        {1.00f, 1.00f, 1.00f}
    };

    float ft = (float)t * 6.0f;
    int lo = min((int)ft, 5);
    float f = ft - lo;

    return {
        S[lo][0] + f * (S[lo + 1][0] - S[lo][0]),
        S[lo][1] + f * (S[lo + 1][1] - S[lo][1]),
        S[lo][2] + f * (S[lo + 1][2] - S[lo][2]),
        0.75f + 0.25f * (float)t
    };
}

vector<float> buildVBO(const vector<Particle>& ps) {
    vector<double> spds;
    spds.reserve(N);

    for (auto& p : ps) {
        spds.push_back(p.spd2);
    }

    sort(spds.begin(), spds.end());

    double p90 = spds[(int)(N * 0.90)];

    int maxN = 0;
    for (auto& p : ps) {
        maxN = max(maxN, p.neighbors);
    }

    vector<float> buf;
    buf.reserve(N * 6);

    for (auto& p : ps) {
        float nx = (float)(p.pos.x / BOX * 2.0 - 1.0);
        float ny = (float)(p.pos.y / BOX * 2.0 - 1.0);

        Col c = toColor(p.spd2, p90, p.neighbors, maxN);

        buf.push_back(nx);
        buf.push_back(ny);
        buf.push_back(c.r);
        buf.push_back(c.g);
        buf.push_back(c.b);
        buf.push_back(c.a);
    }

    return buf;
}

void framebufferCB(GLFWwindow*, int w, int h) {
    glViewport(0, 0, w, h);
}

void processInput(GLFWwindow* w) {
    if (glfwGetKey(w, GLFW_KEY_ESCAPE) == GLFW_PRESS) {
        glfwSetWindowShouldClose(w, true);
    }
}

static unsigned compileShader(unsigned type, const char* src) {
    unsigned s = glCreateShader(type);

    glShaderSource(s, 1, &src, nullptr);
    glCompileShader(s);

    int ok;
    char log[512];

    glGetShaderiv(s, GL_COMPILE_STATUS, &ok);

    if (!ok) {
        glGetShaderInfoLog(s, 512, nullptr, log);
        cerr << log << "\n";
    }

    return s;
}

static unsigned createProgram() {
    const char* vs = R"GLSL(
        #version 330 core

        layout(location = 0) in vec2 aPos;
        layout(location = 1) in vec4 aCol;

        out vec4 vCol;

        void main() {
            gl_Position = vec4(aPos, 0.0, 1.0);

            float luma = dot(aCol.rgb, vec3(0.299, 0.587, 0.114));
            gl_PointSize = 8.0 + luma * 18.0;

            vCol = aCol;
        }
    )GLSL";

    const char* fs = R"GLSL(
        #version 330 core

        in vec4 vCol;
        out vec4 FragColor;

        void main() {
            vec2 d = gl_PointCoord - 0.5;
            float r = length(d);

            if (r > 0.5)
                discard;

            float core  = exp(-r * r * 60.0);
            float inner = exp(-r * r * 18.0);
            float halo  = exp(-r * r * 4.0);

            float a = (core * 1.0 + inner * 0.6 + halo * 0.25) * vCol.a;

            FragColor = vec4(
                vCol.rgb * (core * 2.0 + inner + halo * 0.5),
                a
            );
        }
    )GLSL";

    unsigned v = compileShader(GL_VERTEX_SHADER, vs);
    unsigned f = compileShader(GL_FRAGMENT_SHADER, fs);

    unsigned p = glCreateProgram();

    glAttachShader(p, v);
    glAttachShader(p, f);
    glLinkProgram(p);

    glDeleteShader(v);
    glDeleteShader(f);

    return p;
}

int main() {
    srand((unsigned)time(nullptr));

    vector<Particle> ps(N);

    constexpr double R_EQ = 1.1225;
    constexpr double ROW_H = R_EQ * 0.866025403784;
    constexpr double PI = 3.14159265358979323846;

    int cols = (int)ceil(sqrt((double)N * ROW_H / R_EQ));
    int rows = (N + cols - 1) / cols;

    double ox = (BOX - cols * R_EQ) * 0.5;
    double oy = (BOX - rows * ROW_H) * 0.5;

    auto gauss = [&]() {
        double u1 = (rand() + 1.0) / (RAND_MAX + 2.0);
        double u2 = (rand() + 1.0) / (RAND_MAX + 2.0);
        return sqrt(-2 * log(u1)) * cos(2 * PI * u2);
    };

    double sv = sqrt(T_TARGET);
    Vec2 vcm;

    for (int i = 0; i < N; ++i) {
        int r = i / cols;
        int c = i % cols;

        double hx = (r % 2) ? 0.5 * R_EQ : 0.0;

        ps[i].pos = {
            fmod(ox + c * R_EQ + hx + BOX, BOX),
            fmod(oy + r * ROW_H + BOX, BOX)
        };

        ps[i].vel = {
            gauss() * sv,
            gauss() * sv
        };

        vcm += ps[i].vel;
    }

    vcm = vcm * (1.0 / N);

    for (auto& p : ps) {
        p.vel -= vcm;
    }

    computeForces(ps);
    cacheSpeed(ps);

    glfwInit();

    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_SAMPLES, 4);

    GLFWwindow* win = glfwCreateWindow(
        900,
        900,
        "LJ Molecular Dynamics - Slow Intro",
        nullptr,
        nullptr
    );

    if (!win) {
        cerr << "GLFW fail\n";
        return -1;
    }

    glfwMakeContextCurrent(win);
    glfwSetFramebufferSizeCallback(win, framebufferCB);
    glfwSwapInterval(1);

    if (!gladLoadGLLoader((GLADloadproc)glfwGetProcAddress)) {
        cerr << "GLAD fail\n";
        return -1;
    }

    glEnable(GL_PROGRAM_POINT_SIZE);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE);

    unsigned prog = createProgram();

    auto vboData = buildVBO(ps);

    unsigned VAO, VBO;

    glGenVertexArrays(1, &VAO);
    glGenBuffers(1, &VBO);

    glBindVertexArray(VAO);
    glBindBuffer(GL_ARRAY_BUFFER, VBO);

    glBufferData(
        GL_ARRAY_BUFFER,
        vboData.size() * sizeof(float),
        vboData.data(),
        GL_DYNAMIC_DRAW
    );

    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 6 * sizeof(float), (void*)0);
    glEnableVertexAttribArray(0);

    glVertexAttribPointer(1, 4, GL_FLOAT, GL_FALSE, 6 * sizeof(float), (void*)(2 * sizeof(float)));
    glEnableVertexAttribArray(1);

    glBindBuffer(GL_ARRAY_BUFFER, 0);
    glBindVertexArray(0);

    int frame = 0;
    const int SUBSTEPS = 5;

    while (!glfwWindowShouldClose(win)) {
        processInput(win);

        double dtNow = DT;

        if (frame < 300) {
            dtNow = DT * 0.08; // slow intro for around 5 seconds
        }

        for (int s = 0; s < SUBSTEPS; ++s) {
            halfKick(ps, dtNow);
            drift(ps, dtNow);
            computeForces(ps);
            halfKick(ps, dtNow);
            thermostat(ps);
        }

        cacheSpeed(ps);

        if (frame % 120 == 0) {
            double ke = 0.0;

            for (auto& p : ps) {
                ke += p.spd2;
            }

            double T = ke / (2.0 * N);

            cout << "Frame " << frame
                 << "  T*=" << T
                 << "  dtNow=" << dtNow
                 << "\n";
        }

        vboData = buildVBO(ps);

        glBindBuffer(GL_ARRAY_BUFFER, VBO);
        glBufferSubData(
            GL_ARRAY_BUFFER,
            0,
            vboData.size() * sizeof(float),
            vboData.data()
        );
        glBindBuffer(GL_ARRAY_BUFFER, 0);

        glClearColor(0.0f, 0.0f, 0.01f, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT);

        glUseProgram(prog);
        glBindVertexArray(VAO);
        glDrawArrays(GL_POINTS, 0, N);

        glfwSwapBuffers(win);
        glfwPollEvents();

        frame++;
    }

    glDeleteVertexArrays(1, &VAO);
    glDeleteBuffers(1, &VBO);
    glDeleteProgram(prog);

    glfwTerminate();

    return 0;
}