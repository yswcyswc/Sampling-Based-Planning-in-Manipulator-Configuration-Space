# Homework 2: High-DoF Arm Planning

## Compilation
g++ planner.cpp -o planner.out

## Approach

### RRT
Builds a single tree from the start configuration by sampling random configurations, extending toward them, and stopping when a connection to the goal is found.

Parameters:
- stepSize = PI/7
- maxIters = 20000

### RRT-Connect
Grows two trees from start and goal, connecting them greedily.

Parameters:
- stepSize = PI/7
- maxIters = 20000

### RRT*
Adds rewiring to improve path cost over time.

Parameters:
- stepSize = PI/7
- gamma = 8 * numDOFs
- eta = PI/4
- nearCap = 20
- maxIters = 7000

### PRM
Builds a roadmap and uses Dijkstra to find shortest path.

Parameters:
- NUM_SAMPLES = 1000
- K_NEIGHBORS = 12

## Results

All planners achieved 100% success.

| Planner | Time (s) | Cost |
|--------|---------|------|
| RRT | 0.15 | 19.30 |
| RRT-Connect | 0.09 | 25.34 |
| RRT* | 0.76 | 12.01 |
| PRM | 1.14 | 15.12 |

## Analysis

- RRT*: best path quality
- RRT-Connect: fastest
- PRM: good for reuse
- RRT: baseline

## Limitations

- Linear nearest neighbor search
- PRM struggles in narrow passages
- RRT* lacks full cost propagation
