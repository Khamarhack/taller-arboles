#pragma once
#include <cstdlib>
#include <cstring>
#include <cfloat>
#include <cmath>
#include <functional>
#include <vector>
#include <unordered_map>
#include <queue>
#include <algorithm>

// Reporte
enum Fuente { BODOQUE, TULIO, PATANA, CALCETÍN };

struct Reporte {
    char*  id;
    Fuente fuente;
    double lat, lon, alt;
    char*  titulo;
    long   timestamp;
};

// Nodo del KD-Tree
struct Nodo {
    Reporte  reporte;
    int      dim;          // dimensión de corte: 0=lat 1=lon 2=alt
    bool     eliminado;
    Nodo*    izq;
    Nodo*    der;
};

//Métricas de distancia
enum Metrica { EUCLIDIANA, MANHATTAN, CHEBYSHEV };

//KDTree
struct KDTree {
    Nodo*  raiz;
    int    total;          // nodos insertados (incluyendo eliminados)
};

// Helpers para valores de coordenada por dimensión
inline double coord(const Reporte& r, int d) {
    if (d == 0) return r.lat;
    if (d == 1) return r.lon;
    return r.alt;
}

inline double distEuclid(const Reporte& a, double ql, double qo, double qa) {
    double dl = a.lat - ql, dlo = a.lon - qo, da = a.alt - qa;
    return dl*dl + dlo*dlo + da*da;   // squared — compare before sqrt
}
inline double distManhattan(const Reporte& a, double ql, double qo, double qa) {
    return std::fabs(a.lat-ql) + std::fabs(a.lon-qo) + std::fabs(a.alt-qa);
}
inline double distChebyshev(const Reporte& a, double ql, double qo, double qa) {
    return std::max({std::fabs(a.lat-ql), std::fabs(a.lon-qo), std::fabs(a.alt-qa)});
}

//API
void   kdtree_init(KDTree* t);
void   kdtree_destroy(KDTree* t);
bool   kdtree_insertar(KDTree* t,
                       const char* id, Fuente f,
                       double lat, double lon, double alt,
                       const char* titulo, long ts);
bool   kdtree_eliminar(KDTree* t, const char* id);
Nodo*  kdtree_vecino(KDTree* t,
                     double ql, double qo, double qa,
                     Fuente filtro, bool usaFiltro,
                     Metrica m);
void   kdtree_rango(KDTree* t,
                    double lat_min, double lat_max,
                    double lon_min, double lon_max,
                    double alt_min, double alt_max,
                    std::vector<const Reporte*>& out);
void   kdtree_k_cercanos(KDTree* t,
                         int k,
                         double ql, double qo, double qa,
                         std::vector<std::pair<double,const Reporte*>>& out);
void   kdtree_rebalancear(KDTree* t);
