#ifndef RRT_CONNECT_H
#define RRT_CONNECT_H

#include <vector>
#include <random>
#include <algorithm>
#include <cmath>
#include <utility>

#ifndef PI
#define PI 3.141592654
#endif

struct RRTNode {
    std::vector<double> q;
    int parent;
    double cost;
};

enum RRTConnectStatus {
    RRT_TRAPPED = 0,
    RRT_ADVANCED = 1,
    RRT_REACHED = 2
};

static double rrtConfigDist(const std::vector<double>& a,
                            const std::vector<double>& b) {
    double s = 0.0;
    for (int i = 0; i < (int)a.size(); ++i) {
        double d = a[i] - b[i];
        s += d * d;
    }
    return std::sqrt(s);
}

static double rrtMaxJointDiff(const std::vector<double>& a,
                              const std::vector<double>& b) {
    double m = 0.0;
    for (int i = 0; i < (int)a.size(); ++i) {
        m = std::max(m, std::fabs(a[i] - b[i]));
    }
    return m;
}

static std::vector<double> rrtInterpolateConfig(const std::vector<double>& a,
                                                const std::vector<double>& b,
                                                double t) {
    std::vector<double> out(a.size());
    for (int i = 0; i < (int)a.size(); ++i) {
        out[i] = a[i] + t * (b[i] - a[i]);
    }
    return out;
}

static bool rrtIsValidConfig(const std::vector<double>& q,
                             double* map, int x_size, int y_size, int numofDOFs,
                             int (*IsValidArmConfigurationFn)(double*, int, double*, int, int)) {
    return IsValidArmConfigurationFn(const_cast<double*>(q.data()),
                                     numofDOFs, map, x_size, y_size) != 0;
}

static bool rrtIsValidEdge(const std::vector<double>& a,
                           const std::vector<double>& b,
                           double* map, int x_size, int y_size, int numofDOFs,
                           int (*IsValidArmConfigurationFn)(double*, int, double*, int, int)) {
    double md = rrtMaxJointDiff(a, b);
    int steps = std::max(2, (int)std::ceil(md / (PI / 90.0)));

    for (int i = 0; i <= steps; ++i) {
        double t = (double)i / (double)steps;
        std::vector<double> q = rrtInterpolateConfig(a, b, t);
        if (!rrtIsValidConfig(q, map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) {
            return false;
        }
    }
    return true;
}

static std::vector<double> rrtSampleRandomValidConfig(int numofDOFs,
                                                      double* map, int x_size, int y_size,
                                                      std::mt19937& rng,
                                                      int (*IsValidArmConfigurationFn)(double*, int, double*, int, int)) {
    std::uniform_real_distribution<double> dist(0.0, 2.0 * PI);
    while (true) {
        std::vector<double> q(numofDOFs);
        for (int i = 0; i < numofDOFs; ++i) {
            q[i] = dist(rng);
        }
        if (rrtIsValidConfig(q, map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) {
            return q;
        }
    }
}

static std::vector<double> rrtSampleGoalBiasedConfig(const std::vector<double>& goal,
                                                     int numofDOFs,
                                                     double* map, int x_size, int y_size,
                                                     std::mt19937& rng,
                                                     double goalBias,
                                                     int (*IsValidArmConfigurationFn)(double*, int, double*, int, int)) {
    std::uniform_real_distribution<double> prob(0.0, 1.0);
    if (prob(rng) < goalBias) {
        return goal;
    }
    return rrtSampleRandomValidConfig(numofDOFs, map, x_size, y_size, rng, IsValidArmConfigurationFn);
}

static int rrtNearestNodeIndex(const std::vector<RRTNode>& tree,
                               const std::vector<double>& q) {
    int bestIdx = 0;
    double bestDist = rrtConfigDist(tree[0].q, q);

    for (int i = 1; i < (int)tree.size(); ++i) {
        double d = rrtConfigDist(tree[i].q, q);
        if (d < bestDist) {
            bestDist = d;
            bestIdx = i;
        }
    }
    return bestIdx;
}

static std::vector<double> rrtSteerTowards(const std::vector<double>& from,
                                           const std::vector<double>& to,
                                           double stepSize) {
    double d = rrtConfigDist(from, to);
    if (d <= stepSize) {
        return to;
    }
    return rrtInterpolateConfig(from, to, stepSize / d);
}

static std::vector<std::vector<double> > rrtBuildPathFromTree(const std::vector<RRTNode>& tree,
                                                              int idx) {
    std::vector<std::vector<double> > path;
    while (idx != -1) {
        path.push_back(tree[idx].q);
        idx = tree[idx].parent;
    }
    std::reverse(path.begin(), path.end());
    return path;
}

static std::pair<RRTConnectStatus, int> rrtExtendTree(std::vector<RRTNode>& tree,
                                                      const std::vector<double>& qTarget,
                                                      double stepSize,
                                                      double* map, int x_size, int y_size, int numofDOFs,
                                                      int (*IsValidArmConfigurationFn)(double*, int, double*, int, int)) {
    int nearIdx = rrtNearestNodeIndex(tree, qTarget);
    std::vector<double> qNew = rrtSteerTowards(tree[nearIdx].q, qTarget, stepSize);

    if (rrtConfigDist(qNew, tree[nearIdx].q) < 1e-9) {
        return std::make_pair(RRT_TRAPPED, -1);
    }

    if (!rrtIsValidEdge(tree[nearIdx].q, qNew,
                        map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) {
        return std::make_pair(RRT_TRAPPED, -1);
    }

    RRTNode node;
    node.q = qNew;
    node.parent = nearIdx;
    node.cost = tree[nearIdx].cost + rrtConfigDist(tree[nearIdx].q, qNew);
    tree.push_back(node);

    int newIdx = (int)tree.size() - 1;

    if (rrtConfigDist(qNew, qTarget) < 1e-6) {
        return std::make_pair(RRT_REACHED, newIdx);
    }
    return std::make_pair(RRT_ADVANCED, newIdx);
}

static std::pair<RRTConnectStatus, int> rrtConnectTree(std::vector<RRTNode>& tree,
                                                       const std::vector<double>& qTarget,
                                                       double stepSize,
                                                       double* map, int x_size, int y_size, int numofDOFs,
                                                       int (*IsValidArmConfigurationFn)(double*, int, double*, int, int)) {
    int lastIdx = -1;

    while (true) {
        std::pair<RRTConnectStatus, int> res =
            rrtExtendTree(tree, qTarget, stepSize,
                          map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn);

        if (res.first == RRT_TRAPPED) {
            return std::make_pair(RRT_TRAPPED, lastIdx);
        }
        lastIdx = res.second;
        if (res.first == RRT_REACHED) {
            return std::make_pair(RRT_REACHED, lastIdx);
        }
    }
}

static std::vector<std::vector<double> > rrtStitchMeetingPath(const std::vector<RRTNode>& startTree,
                                                              int startIdx,
                                                              const std::vector<RRTNode>& goalTree,
                                                              int goalIdx) {
    std::vector<std::vector<double> > p1 = rrtBuildPathFromTree(startTree, startIdx);
    std::vector<std::vector<double> > p2 = rrtBuildPathFromTree(goalTree, goalIdx);

    std::reverse(p2.begin(), p2.end());
    for (int i = 1; i < (int)p2.size(); ++i) {
        p1.push_back(p2[i]);
    }
    return p1;
}

static std::vector<std::vector<double> > runRRTConnectPlanner(
    double* map, int x_size, int y_size,
    const std::vector<double>& start,
    const std::vector<double>& goal,
    int numofDOFs,
    int (*IsValidArmConfigurationFn)(double*, int, double*, int, int),
    int& numVerticesGenerated)
{
    std::random_device rd;
    std::mt19937 rng(rd());

    const double stepSize = PI / 7.0;
    const int maxIters = 20000;

    std::vector<RRTNode> treeA(1), treeB(1);
    treeA[0].q = start;
    treeA[0].parent = -1;
    treeA[0].cost = 0.0;

    treeB[0].q = goal;
    treeB[0].parent = -1;
    treeB[0].cost = 0.0;

    bool treeAIsStartTree = true;

    for (int iter = 0; iter < maxIters; ++iter) {
        std::vector<double> qRand =
            rrtSampleRandomValidConfig(numofDOFs, map, x_size, y_size, rng, IsValidArmConfigurationFn);

        std::pair<RRTConnectStatus, int> ares =
            rrtExtendTree(treeA, qRand, stepSize,
                          map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn);

        if (ares.first != RRT_TRAPPED) {
            const std::vector<double>& qNew = treeA[ares.second].q;

            std::pair<RRTConnectStatus, int> bres =
                rrtConnectTree(treeB, qNew, stepSize,
                               map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn);

            if (bres.first == RRT_REACHED) {
                numVerticesGenerated = (int)treeA.size() + (int)treeB.size();
                if (treeAIsStartTree) {
                    return rrtStitchMeetingPath(treeA, ares.second, treeB, bres.second);
                } else {
                    return rrtStitchMeetingPath(treeB, bres.second, treeA, ares.second);
                }
            }
        }

        std::swap(treeA, treeB);
        treeAIsStartTree = !treeAIsStartTree;
    }

    numVerticesGenerated = (int)treeA.size() + (int)treeB.size();
    return {};
}

#endif