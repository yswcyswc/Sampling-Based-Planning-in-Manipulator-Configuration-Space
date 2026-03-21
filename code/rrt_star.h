#ifndef RRT_STAR_H
#define RRT_STAR_H

/*
Main loop:
  V <- {xinit}; E <- {};
  while i < N do
      G <- (V, E);
      xrand <- Sample(i); i <- i + 1;
      (V, E) <- Extend(G, xrand)

Extend(G, x):
  V' <- V; E' <- E;
  xnearest <- Nearest(G, x);
  xnew <- Steer(xnearest, x);
  if ObstacleFree(xnearest, xnew) then
      V' <- V U {xnew};
      xmin <- xnearest;
      Xnear <- Near(G, xnew, |V|);
      for all xnear in Xnear do
          if ObstacleFree(xnear, xnew) then
              c <- Cost(xnear) + c(Line[xnear, xnew]);
              if c < Cost(xnew) then
                  xmin <- xnear;
      E' <- E U {(xmin, xnew)};
      for all xnear in Xnear \ {xmin} do
          if ObstacleFree(xnew, xnear) and
             Cost(xnear) > Cost(xnew) + c(Line[xnew, xnear]) then
              xparent <- Parent(xnear);
              replace edge (xparent, xnear) by (xnew, xnear)
*/

#include <vector>
#include <random>
#include <algorithm>
#include <cmath>
#include <utility>

#ifndef PI
#define PI 3.141592654
#endif

static double rrtStarNearRadius(int n, int d, double gamma, double eta) {
    if (n <= 1) return eta;
    double val = gamma * std::pow(std::log((double)n) / (double)n, 1.0 / (double)d);
    return std::min(val, eta);
}

static std::vector<int> rrtStarNearNodeIndices(const std::vector<RRTNode>& tree,
                                               const std::vector<double>& q,
                                               double radius,
                                               int nearCap) {
    std::vector<std::pair<double, int> > cand;
    cand.reserve(tree.size());

    for (int i = 0; i < (int)tree.size(); ++i) {
        double d = rrtConfigDist(tree[i].q, q);
        if (d <= radius) {
            cand.push_back(std::make_pair(d, i));
        }
    }

    std::sort(cand.begin(), cand.end());
    if ((int)cand.size() > nearCap) cand.resize(nearCap);

    std::vector<int> near;
    near.reserve(cand.size());
    for (int i = 0; i < (int)cand.size(); ++i) near.push_back(cand[i].second);
    return near;
}

static std::pair<bool, int> rrtStarExtendTree(
    std::vector<RRTNode>& tree,
    const std::vector<double>& qTarget,
    double stepSize,
    double gamma,
    double eta,
    int nearCap,
    double* map, int x_size, int y_size, int numofDOFs,
    int (*IsValidArmConfigurationFn)(double*, int, double*, int, int))
{
    int nearestIdx = rrtNearestNodeIndex(tree, qTarget);
    std::vector<double> qNew = rrtSteerTowards(tree[nearestIdx].q, qTarget, stepSize);

    if (rrtConfigDist(qNew, tree[nearestIdx].q) < 1e-9)
        return std::make_pair(false, -1);

    if (!rrtIsValidEdge(tree[nearestIdx].q, qNew,
                        map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn))
        return std::make_pair(false, -1);

    double nearRadius = rrtStarNearRadius((int)tree.size() + 1, numofDOFs, gamma, eta);
    std::vector<int> near = rrtStarNearNodeIndices(tree, qNew, nearRadius, nearCap);

    bool hasNearest = false;
    for (int i = 0; i < (int)near.size(); ++i)
        if (near[i] == nearestIdx) { hasNearest = true; break; }
    if (!hasNearest) near.push_back(nearestIdx);

    int bestParent = nearestIdx;
    double bestCost   = tree[nearestIdx].cost + rrtConfigDist(tree[nearestIdx].q, qNew);

    for (int i = 0; i < (int)near.size(); ++i) {
        int idx = near[i];
        double candCost = tree[idx].cost + rrtConfigDist(tree[idx].q, qNew);
        if (candCost + 1e-9 >= bestCost) continue;
        if (!rrtIsValidEdge(tree[idx].q, qNew,
                            map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) continue;
        bestCost = candCost;
        bestParent = idx;
    }

    RRTNode newNode;
    newNode.q = qNew;
    newNode.parent = bestParent;
    newNode.cost = bestCost;
    tree.push_back(newNode);
    int newIdx = (int)tree.size() - 1;

    // Rewire
    for (int i = 0; i < (int)near.size(); ++i) {
        int idx = near[i];
        if (idx == bestParent) continue;
        double rewiredCost = tree[newIdx].cost + rrtConfigDist(tree[newIdx].q, tree[idx].q);
        if (rewiredCost + 1e-9 >= tree[idx].cost) continue;
        if (!rrtIsValidEdge(tree[newIdx].q, tree[idx].q,
                            map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) continue;
        tree[idx].parent = newIdx;
        tree[idx].cost = rewiredCost;
    }

    return std::make_pair(true, newIdx);
}

static std::vector<std::vector<double> > runRRTStarPlanner(
    double* map, int x_size, int y_size,
    const std::vector<double>& start,
    const std::vector<double>& goal,
    int numofDOFs,
    int (*IsValidArmConfigurationFn)(double*, int, double*, int, int),
    int& numVerticesGenerated)
{
    if (rrtIsValidEdge(start, goal, map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) {
        numVerticesGenerated = 2;
        return { start, goal };
    }

    std::random_device rd;
    std::mt19937 rng(rd());

    const double stepSize = PI / 7.0;
    const double gamma = 8.0 * numofDOFs;
    const double eta = PI / 4.0;
    const int nearCap = 20;
    const int maxIters = 8000;

    std::vector<RRTNode> tree(1);
    tree[0].q = start;
    tree[0].parent = -1;
    tree[0].cost = 0.0;

    int    bestGoalParent = -1;
    double bestGoalCost = 1e100;

    for (int iter = 0; iter < maxIters; ++iter) {
        std::vector<double> qRand =
            rrtSampleRandomValidConfig(numofDOFs, map, x_size, y_size,
                                       rng, IsValidArmConfigurationFn);

        std::pair<bool, int> res =
            rrtStarExtendTree(tree, qRand, stepSize, gamma, eta, nearCap,
                              map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn);

        if (!res.first) continue;

        int newIdx = res.second;
        if (rrtIsValidEdge(tree[newIdx].q, goal,
                           map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) {
            double totalCost = tree[newIdx].cost + rrtConfigDist(tree[newIdx].q, goal);
            if (totalCost < bestGoalCost) {
                bestGoalCost = totalCost;
                bestGoalParent = newIdx;
            }
        }
    }

    numVerticesGenerated = (int)tree.size();

    if (bestGoalParent == -1) return {};

    RRTNode goalNode;
    goalNode.q = goal;
    goalNode.parent = bestGoalParent;
    goalNode.cost = bestGoalCost;
    tree.push_back(goalNode);

    numVerticesGenerated = (int)tree.size();
    return rrtBuildPathFromTree(tree, (int)tree.size() - 1);
}

#endif