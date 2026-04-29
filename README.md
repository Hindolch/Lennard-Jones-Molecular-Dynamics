# Lennard-Jones Molecular Dynamics (C++ + OpenGL)

A real-time **2D molecular dynamics simulation** using the Lennard-Jones potential, visualized with OpenGL.

---

## Features

* Lennard-Jones particle interactions (repulsion + attraction)
* Periodic boundary conditions
* Isokinetic thermostat (fixed temperature)
* Density + velocity-based coloring
* Real-time visualization using OpenGL

---

## What it shows

* 🔵 Blue → fast, sparse (gas-like)
* 🟣 Purple → intermediate regions
* 🟡 Yellow → dense clusters (liquid-like)
* ⚪ White → high interaction zones

👉 Clusters emerge naturally from physical forces (not chemical bonding).

---

## 🎥 Demo

* Simulation runs via the executable (`app.exe`)
* Record the window using screen capture tools (e.g., OBS / Xbox Game Bar)

---

## 🛠️ Build & Run (Windows + MSYS2)

```bash
g++ src/main.cpp src_glad/glad.c \
 -Iinclude \
 -IC:/msys64/ucrt64/include \
 -LC:/msys64/ucrt64/lib \
 -lglfw3 -lopengl32 -lgdi32 \
 -o app.exe

.\app.exe
```

---

## ⚙️ Notes

* 2D simulation (not 3D)
* Physics runs on CPU
* GPU is used for rendering only
* Intro is slowed slightly for recording, then runs at normal speed

