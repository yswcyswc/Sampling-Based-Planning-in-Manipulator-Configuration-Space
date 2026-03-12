#ifndef PRM_H
#define PRM_H

#include <vector>
#include <random>
#include <algorithm>
#include <cmath>

#ifndef PI
#define PI 3.141592654
#endif

static double prmConfigDist(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (int i = 0; i < (int)a.size(); ++i) {
        double d = a[i] - b[i];
        s += d * d;
    }
    return std::sqrt(s);
}

static double prmMaxJointDiff(const std::vector<double>& a, const std::vector<double>& b) {
    double m = 0.0;
    for (int i = 0; i < (int)a.size(); ++i) {
        m = std::max(m, std::fabs(a[i] - b[i]));
    }
    return m;
}

static std::vector<double> prmInterpolateConfig(const std::vector<double>& a, const std::vector<double>& b, double t) {
    std::vector<double> out(a.size());
    for (int i = 0; i < (int)a.size(); ++i) {
        out[i] = a[i] + t * (b[i] - a[i]);
    }
    return out;
}

static bool prmIsValidConfig(const std::vector<double>& q, double* map, int x_size, int y_size, int numofDOFs,
                             int (*IsValidArmConfigurationFn)(double*, int, double*, int, int)) {
    return IsValidArmConfigurationFn(const_cast<double*>(q.data()), numofDOFs, map, x_size, y_size) != 0;
}

static bool prmIsValidEdge(const std::vector<double>& a, const std::vector<double>& b,
                           double* map, int x_size, int y_size, int numofDOFs,
                           int (*IsValidArmConfigurationFn)(double*, int, double*, int, int)) {
    double md = prmMaxJointDiff(a, b);
    int steps = std::max(2, (int)std::ceil(md / (PI / 60.0)));
    for (int i = 0; i <= steps; ++i) {
        double t = (double)i / (double)steps;
        std::vector<double> q = prmInterpolateConfig(a, b, t);
        if (!prmIsValidConfig(q, map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) {
            return false;
        }
    }
    return true;
}

static std::vector<double> prmSampleRandomValidConfig(int numofDOFs, double* map, int x_size, int y_size,
                                                      std::mt19937& rng,
                                                      int (*IsValidArmConfigurationFn)(double*, int, double*, int, int)) {
    std::uniform_real_distribution<double> dist(0.0, 2.0 * PI);
    while (true) {
        std::vector<double> q(numofDOFs);
        for (int i = 0; i < numofDOFs; ++i) {
            q[i] = dist(rng);
        }
        if (prmIsValidConfig(q, map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) {
            return q;
        }
    }
}

static std::vector<std::vector<double> > prmShortcutPath(const std::vector<std::vector<double> >& path,
                                                         double* map, int x_size, int y_size, int numofDOFs,
                                                         int (*IsValidArmConfigurationFn)(double*, int, double*, int, int)) {
    if (path.size() <= 2) {
        return path;
    }
    std::vector<std::vector<double> > newPath;
    int i = 0;
    while (i < (int)path.size() - 1) {
        int j = (int)path.size() - 1;
        while (j > i + 1) {
            if (prmIsValidEdge(path[i], path[j], map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) {
                break;
            }
            --j;
        }
        newPath.push_back(path[i]);
        i = j;
    }
    newPath.push_back(path.back());
    return newPath;
}

static std::vector<std::vector<double> > runPRMPlanner(double* map, int x_size, int y_size,
                                                       const std::vector<double>& start,
                                                       const std::vector<double>& goal,
                                                       int numofDOFs,
                                                       int (*IsValidArmConfigurationFn)(double*, int, double*, int, int)) {
    if (prmIsValidEdge(start, goal, map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) {
        std::vector<std::vector<double> > direct;
        direct.push_back(start);
        direct.push_back(goal);
        return direct;
    }

    std::random_device rd;
    std::mt19937 rng(rd());

    const int NUM_SAMPLES = 300;
    const int K_NEIGHBORS = 12;

    std::vector<std::vector<double> > verts;
    verts.reserve(NUM_SAMPLES + 2);
    verts.push_back(start);
    verts.push_back(goal);

    for (int i = 0; i < NUM_SAMPLES; ++i) {
        verts.push_back(prmSampleRandomValidConfig(numofDOFs, map, x_size, y_size, rng, IsValidArmConfigurationFn));
    }

    int n = (int)verts.size();
    std::vector<std::vector<std::pair<int, double> > > adj(n);

    for (int i = 0; i < n; ++i) {
        std::vector<std::pair<double, int> > nbrs;
        nbrs.reserve(n - 1);
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            nbrs.push_back(std::make_pair(prmConfigDist(verts[i], verts[j]), j));
        }
        std::sort(nbrs.begin(), nbrs.end());

        int added = 0;
        for (int t = 0; t < (int)nbrs.size() && added < K_NEIGHBORS; ++t) {
            int j = nbrs[t].second;
            double w = nbrs[t].first;
            if (prmIsValidEdge(verts[i], verts[j], map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn)) {
                adj[i].push_back(std::make_pair(j, w));
                adj[j].push_back(std::make_pair(i, w));
                ++added;
            }
        }
    }

    const double INF = 1e100;
    std::vector<double> dist(n, INF);
    std::vector<int> parent(n, -1);
    std::vector<int> used(n, 0);
    dist[0] = 0.0;

    for (int it = 0; it < n; ++it) {
        int v = -1;
        double best = INF;
        for (int i = 0; i < n; ++i) {
            if (!used[i] && dist[i] < best) {
                best = dist[i];
                v = i;
            }
        }
        if (v == -1) break;
        if (v == 1) break;
        used[v] = 1;

        for (int ei = 0; ei < (int)adj[v].size(); ++ei) {
            int to = adj[v][ei].first;
            double w = adj[v][ei].second;
            if (dist[v] + w < dist[to]) {
                dist[to] = dist[v] + w;
                parent[to] = v;
            }
        }
    }

    if (parent[1] == -1) {
        return std::vector<std::vector<double> >();
    }

    std::vector<std::vector<double> > path;
    int cur = 1;
    while (cur != -1) {
        path.push_back(verts[cur]);
        cur = parent[cur];
    }
    std::reverse(path.begin(), path.end());
    return prmShortcutPath(path, map, x_size, y_size, numofDOFs, IsValidArmConfigurationFn);
}

#endif