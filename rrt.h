#ifndef RRT_H
#define RRT_H

/*
BUILD_RRT(qinit)
   T.init(qinit);
   for k = 1 to K do
       qrand <- RANDOM_CONFIG();
       EXTEND(T, qrand);
   Return T

EXTEND(T, q)
  qnear <- NEAREST_NEIGHBOR(q, T);
  if NEW_CONFIG(q, qnear, qnew) then
      T.add_vertex(qnew);
      T.add_edge(qnear, qnew);
      if qnew = q then Return Reached;
      else Return Advanced;
  Return Trapped;
*/

#include <vector>
#include <random>
#include <algorithm>
#include <cmath>
#include <utility>

#ifndef PI
#define PI 3.141592654
#endif

static std::vector<std::vector<double> > runRRTPlanner(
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
    const int maxIters = 20000;

    std::vector<RRTNode> tree(1);
    tree[0].q  = start;
    tree[0].parent = -1;
    tree[0].cost = 0.0;

    for (int iter = 0; iter < maxIters; ++iter) {
        std::vector<double> qRand =
            rrtSampleRandomValidConfig(numofDOFs, map, x_size, y_size,
                                       rng, IsValidArmConfigurationFn);

        std::pair<RRTConnectStatus, int> res =
            rrtExtendTree(tree, qRand, stepSize,
                          map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn);

        if (res.first == RRT_TRAPPED) continue;

        int idx = res.second;
        if (rrtIsValidEdge(tree[idx].q, goal,
                           map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) {
            RRTNode goalNode;
            goalNode.q = goal;
            goalNode.parent = idx;
            goalNode.cost = tree[idx].cost + rrtConfigDist(tree[idx].q, goal);
            tree.push_back(goalNode);

            numVerticesGenerated = (int)tree.size();
            return rrtBuildPathFromTree(tree, (int)tree.size() - 1);
        }
    }

    numVerticesGenerated = (int)tree.size();
    return {};
}

#endif