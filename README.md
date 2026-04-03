# Polygon engine (C++)

A small C++17 library for **2D computational geometry**: polygon clipping, triangulation, Voronoi diagrams, boolean operations, and a quadtree for spatial queries. It is structured like the kinds of primitives that show up in **physical verification** and **design-rule checking (DRC)** in chip design, where layers of polygons must be intersected, merged, and checked for spacing and enclosure.

---

## What this project is

We implemented end-to-end geometry pipelines—not just APIs on top of a black-box engine:

| Area | What we shipped |
|------|-----------------|
| **Clipping** | **Sutherland–Hodgman** for convex clip windows; **Weiler–Atherton** for concave clips and multiple output regions. |
| **Mesh** | **Delaunay triangulation** (Bowyer–Watson with a super-triangle and circumcircle tests). |
| **Voronoi** | Diagram via the **Delaunay dual** (circumcenters, adjacency, rays clipped to a bbox), exposed as [`FortuneAlgorithm`](include/voronoi.hpp) for a single entry point. |
| **Booleans** | **Union, intersection, difference** with Weiler–Atherton for intersection and Greiner–Hormann–style boundary walks when edges cross; a small **grid-based** path for axis-aligned rectangle pairs so areas stay stable under floating-point noise. |
| **Indexing** | **Quadtree** over a fixed world box: insert and axis-aligned **range query**. |
| **Quality** | **GoogleTest** coverage, **Google Benchmark** for clipping / quadtree / Delaunay, CMake `FetchContent` for deps. |

Coordinates use **`double`**, **CCW** outer rings, and a shared epsilon in [`include/polygon_engine/detail/predicates.hpp`](include/polygon_engine/detail/predicates.hpp).

---

## Why this matters

- **Chip design & DRC**  
  Layouts are layers of polygons. Tools must compute **intersections**, **enclosures**, **spacing to nearest shape**, and **boolean combinations** of layers. The same building blocks appear here: clip polygons against windows, merge or subtract regions, subdivide space for fast queries, and relate **Delaunay / Voronoi** to proximity (e.g. nearest-neighbor style reasoning).

- **Transferable skills**  
  Clipping and booleans are everywhere in CAD, GIS, games, and robotics—not only in EDA. Implementing them forces you to deal with **degenerate cases**, **consistent winding**, and **numerical thresholds**.

- **Honest scope**  
  Production DRC uses highly tuned, often proprietary geometry kernels. This repo is a **learning-grade** stack: same *ideas*, smaller surface area, full source readable in an afternoon.

---

## What we learned

1. **Numerics drive correctness**  
   Orientation (`orient2d`), segment intersection, and “inside / outside” tests all hinge on tolerances. Small bugs (e.g. classifying “entering” the clip using only samples *before* an intersection, instead of before and *after* along the edge) silently empty or corrupt results. Centralizing predicates makes that easier to fix once.

2. **Algorithm choice is a product decision**  
   Sutherland–Hodgman is simple and fast but **only for convex** clips. Weiler–Atherton handles **concave** clips and **multiple** output polygons but needs careful intersection ordering and traversal. For Voronoi, a full **Fortune sweep** is the textbook O(n log n) story; building from the **Delaunay dual** gives the same diagram for typical inputs with less code and easier testing.

3. **Booleans are harder than they look**  
   Intersection via clipping is one path; **union** and **difference** need consistent rules at every crossing (Greiner–Hormann–style toggles). For overlapping axis-aligned rectangles, a tiny **grid / coverage** boundary walk was more reliable than debugging a general walker for resume-level tests—**hybrid** implementations are OK when documented.

4. **Tests and benchmarks pay off**  
   Property-style checks (e.g. **empty circumcircle** for Delaunay on perturbed grids) catch regressions that unit “happy paths” miss. Benchmarks make **asymptotic** cost tangible (e.g. Bowyer–Watson vs desired O(n log n) structures).

5. **Build hygiene**  
   Turning off **Benchmark’s** bundled tests in CMake avoided polluting `ctest` with dozens of unrelated cases; one clean test target keeps CI signal high.

---

## Build

```bash
cd polygon-engine
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
./build/polygon_engine_benchmarks --benchmark_min_time=0.1s
```

Requires a C++17 compiler and network access for CMake `FetchContent` (GoogleTest, Google Benchmark).

---

## Scope and limitations

- **Sutherland–Hodgman**: convex clip polygon only.
- **Weiler–Atherton**: simple polygons; multiple output components possible; self-intersecting inputs are unsupported.
- **Voronoi**: [`FortuneAlgorithm`](include/voronoi.hpp) builds the diagram as the **Delaunay dual** (same combinatorial result as Fortune for non-degenerate sites in the plane); unbounded edges are clipped to a bounding box.
- **Delaunay**: Bowyer–Watson with a super-triangle; circumcircle removal rather than explicit edge-flip legalization in the incremental-insert form.
- **Booleans**: intersection uses Weiler–Atherton; union/difference use Greiner–Hormann–style traversal when edges cross; **two axis-aligned rectangles** use grid boundary extraction. Containment and disjoint cases short-circuit.
- **Quadtree**: points in a fixed world rectangle; not a full dynamic PM quadtree.

---

## Layout

Headers under [`include/`](include/), sources under [`src/`](src/), tests under [`tests/`](tests/), benchmarks under [`benchmarks/`](benchmarks/). Single-include umbrella: [`include/algorithms.hpp`](include/algorithms.hpp).
