#include <iostream>
#include <iomanip>
#include <chrono>
#include <fstream>
#include <filesystem>
#include <string>
#include <vector>
#include <utility>
#include <stdexcept>
#include <cmath>
#include <algorithm>
#include <thread>
#include <atomic>
#include <mutex>
#include <map>
#include <cstdlib>

using namespace std;

// ============================================================================
// CONFIGURACIÓN GLOBAL Y CONTROL DE TIEMPO POR HILO
// ============================================================================

static const int LIMITE_EXPONENCIAL = 20;
static const double PRESUPUESTO_CHVATAL_ERDOS = 1e8;
static const bool USAR_TODOS_LOS_CORTES_MINIMOS = false;

static double combinaciones(int n, int k) {
    if (k < 0 || k > n) return 0.0;
    double r = 1.0;
    for (int i = 1; i <= k; i++) {
        r = r * (n - k + i) / i;
    }
    return r;
}

struct TiempoAgotado {};
static thread_local chrono::steady_clock::time_point g_limiteTiempo;
static thread_local bool g_limiteActivo = false;
static thread_local unsigned int g_contadorTiempo = 0;

static void fijarLimiteMs(long long ms) {
    g_limiteTiempo = chrono::steady_clock::now() + chrono::milliseconds(ms);
    g_contadorTiempo = 0;
    g_limiteActivo = true;
}

static void quitarLimiteTiempo() {
    g_limiteActivo = false;
}

static inline void verificarTiempo() {
    if (!g_limiteActivo) return;
    if (((++g_contadorTiempo) & 255u) == 0 && chrono::steady_clock::now() > g_limiteTiempo) {
        throw TiempoAgotado();
    }
}

struct ResultadoHamiltoniano {
    bool esHamiltoniano;
    string metodo;
};

// ============================================================================
// 1. CLASE GRAFO (CONSTRUCCIÓN, REPRESENTACIÓN Y DECODIFICADOR GRAPH6)
// ============================================================================
class Grafo {
private:
    vector<vector<int>> matrizAdyacencia;
    int numVertices;
    vector<string> vertices;

public:
    Grafo() : numVertices(0) {}

    int buscarIndice(const string& vertice) const {
        for (int i = 0; i < (int)vertices.size(); i++) {
            if (vertices[i] == vertice) {
                return i;
            }
        }
        return -1;
    }

    void addV(const string& vertice) {
        if (buscarIndice(vertice) != -1) {
            return;
        }
        numVertices++;
        vertices.push_back(vertice);
        for (int i = 0; i < (int)matrizAdyacencia.size(); i++) {
            matrizAdyacencia[i].push_back(0);
        }
        vector<int> nueva_fila(vertices.size(), 0);
        matrizAdyacencia.push_back(nueva_fila);
    }

    void addA(const string& v1, const string& v2, int peso) {
        int nv1 = buscarIndice(v1);
        int nv2 = buscarIndice(v2);
        if (v1 != v2 && nv1 != -1 && nv2 != -1) {
            matrizAdyacencia[nv1][nv2] = peso;
            matrizAdyacencia[nv2][nv1] = peso;
        }
    }

    void eliminarV(const string& vertice) {
        int indice = buscarIndice(vertice);
        if (indice != -1) {
            for (int i = 0; i < (int)matrizAdyacencia.size(); i++) {
                matrizAdyacencia[i].erase(matrizAdyacencia[i].begin() + indice);
            }
            matrizAdyacencia.erase(matrizAdyacencia.begin() + indice);
            vertices.erase(vertices.begin() + indice);
            numVertices--;
        }
    }

    void llenaraux(Grafo& aux) const {
        aux.setMatrizAdyacencia(matrizAdyacencia);
        aux.setVertices(vertices);
        aux.setNumVertices(numVertices);
    }

    // Decodificador graph6: https://users.cecs.anu.edu.au/~bdm/data/formats.txt
    void cargarDesdeGraph6(string g6, string nombreGrafoBase) {
        (void)nombreGrafoBase;

        while (!g6.empty() && (g6.back() == '\r' || g6.back() == '\n' ||
                               g6.back() == ' '  || g6.back() == '\t')) {
            g6.pop_back();
        }
        size_t ini = 0;
        while (ini < g6.size() && (g6[ini] == ' ' || g6[ini] == '\t')) ini++;
        g6 = g6.substr(ini);

        const string cabecera = ">>graph6<<";
        if (g6.compare(0, cabecera.size(), cabecera) == 0) {
            g6 = g6.substr(cabecera.size());
        }

        if (g6.empty()) {
            throw std::invalid_argument("La cadena graph6 esta vacia.");
        }
        for (size_t c = 0; c < g6.size(); c++) {
            unsigned char ch = static_cast<unsigned char>(g6[c]);
            if (ch < 63 || ch > 126) {
                throw std::invalid_argument("graph6 con caracter invalido.");
            }
        }

        vertices.clear();
        matrizAdyacencia.clear();
        numVertices = 0;

        size_t idx = 0;
        int n;
        if (g6[0] == '~') {
            if (g6.size() >= 2 && g6[1] == '~') {
                throw std::invalid_argument("graph6 con n >= 258048 no soportado.");
            }
            if (g6.size() < 4) {
                throw std::invalid_argument("graph6 truncado en la cabecera de n.");
            }
            n = ((g6[1] - 63) << 12) | ((g6[2] - 63) << 6) | (g6[3] - 63);
            idx = 4;
        } else {
            n = g6[0] - 63;
            idx = 1;
        }

        size_t bitsNecesarios = static_cast<size_t>(n) * (n > 0 ? n - 1 : 0) / 2;
        size_t bytesNecesarios = (bitsNecesarios + 5) / 6;
        if (g6.size() - idx < bytesNecesarios) {
            throw std::invalid_argument("graph6 truncado: faltan datos de aristas.");
        }

        for (int i = 0; i < n; ++i) {
            addV(to_string(i));
        }

        int k = 0;
        int current_val = 0;
        for (int j = 1; j < n; ++j) {
            for (int i = 0; i < j; ++i) {
                if (k == 0) {
                    current_val = static_cast<unsigned char>(g6[idx++]) - 63;
                    k = 6;
                }
                k--;
                int bit = (current_val >> k) & 1;
                if (bit == 1) {
                    addA(to_string(i), to_string(j), 1);
                }
            }
        }
    }

    const vector<vector<int>>& getMatriz() const { return matrizAdyacencia; }
    const vector<string>& getVertices() const { return vertices; }
    int getNumVertices() const { return numVertices; }

    void setMatrizAdyacencia(const vector<vector<int>>& nuevaMatriz) { matrizAdyacencia = nuevaMatriz; }
    void setVertices(const vector<string>& nuevosVertices) { vertices = nuevosVertices; }
    void setNumVertices(int n) { numVertices = n; }
};

// ============================================================================
// 2. OPERACIONES ELEMENTALES SOBRE GRAFOS
// ============================================================================
class OPElementales {
public:
    static vector<int> gradosTodos(const Grafo& G) {
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        vector<int> g(n, 0);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (adj[i][j] != 0) g[i]++;
            }
        }
        return g;
    }

    static vector<int> gradoG(const Grafo& G) {
        int n = G.getNumVertices();
        if (n == 0) {
            return vector<int>(3, 0);
        }
        const auto& adj = G.getMatriz();
        int minG = n;
        int maxG = 0;
        int prom = 0;
        for (int i = 0; i < n; i++) {
            int cont = 0;
            for (int j = 0; j < n; j++) {
                if (adj[i][j] != 0) cont++;
            }
            if (cont > maxG) maxG = cont;
            if (cont < minG) minG = cont;
            prom += cont;
        }
        prom = prom / n;
        return {minG, maxG, prom};
    }

    static bool esCompleto(const Grafo& G) {
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (adj[i][j] == 0) return false;
            }
        }
        return true;
    }

    static bool desconexoSin(const Grafo& G, const vector<char>& elim) {
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        int restantes = 0, inicio = -1;
        for (int i = 0; i < n; i++) {
            if (!elim[i]) {
                restantes++;
                if (inicio < 0) inicio = i;
            }
        }
        if (restantes <= 1) return false;

        vector<char> visitado(n, 0);
        vector<int> pila;
        pila.push_back(inicio);
        visitado[inicio] = 1;
        int contados = 1;
        while (!pila.empty()) {
            int actual = pila.back();
            pila.pop_back();
            const vector<int>& fila = adj[actual];
            for (int i = 0; i < n; i++) {
                if (fila[i] != 0 && !elim[i] && !visitado[i]) {
                    visitado[i] = 1;
                    contados++;
                    pila.push_back(i);
                }
            }
        }
        return contados < restantes;
    }

    static bool esDesconexo(const Grafo& G) {
        vector<char> elim(G.getNumVertices(), 0);
        return desconexoSin(G, elim);
    }

    static vector<Grafo> componentesConexas(const Grafo& G) {
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        const auto& verts = G.getVertices();
        vector<Grafo> componentes;
        vector<bool> visitado(n, false);

        for (int s = 0; s < n; s++) {
            if (!visitado[s]) {
                Grafo componente;
                vector<int> idxs;
                vector<int> pila;
                pila.push_back(s);
                visitado[s] = true;
                while (!pila.empty()) {
                    int actual = pila.back();
                    pila.pop_back();
                    componente.addV(verts[actual]);
                    idxs.push_back(actual);
                    for (int j = 0; j < n; j++) {
                        if (adj[actual][j] != 0 && !visitado[j]) {
                            visitado[j] = true;
                            pila.push_back(j);
                        }
                    }
                }
                int m = componente.getNumVertices();
                const auto& cVerts = componente.getVertices();
                for (int i = 0; i < m; i++) {
                    for (int j = i + 1; j < m; j++) {
                        if (adj[idxs[i]][idxs[j]] != 0) {
                            componente.addA(cVerts[i], cVerts[j], adj[idxs[i]][idxs[j]]);
                        }
                    }
                }
                componentes.push_back(componente);
            }
        }
        return componentes;
    }

    static vector<unsigned long long> mascarasAdyacencia(const Grafo& G) {
        int n = G.getNumVertices();
        if (n > 64) {
            throw std::invalid_argument("mascarasAdyacencia requiere n <= 64.");
        }
        const auto& adj = G.getMatriz();
        vector<unsigned long long> masks(n, 0ULL);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (adj[i][j] != 0) masks[i] |= (1ULL << j);
            }
        }
        return masks;
    }

    static int contarComponentesMascara(const vector<unsigned long long>& adj,
                                        unsigned long long resto, int& impares) {
        int comp = 0;
        impares = 0;
        while (resto) {
            unsigned long long compMask = resto & (~resto + 1ULL);
            unsigned long long frontera = compMask;
            while (frontera) {
                int v = __builtin_ctzll(frontera);
                frontera &= frontera - 1ULL;
                unsigned long long nuevos = adj[v] & resto & ~compMask;
                compMask |= nuevos;
                frontera |= nuevos;
            }
            comp++;
            if (__builtin_popcountll(compMask) & 1) impares++;
            resto &= ~compMask;
        }
        return comp;
    }
};

// ============================================================================
// 3. CONECTIVIDAD Y CONJUNTOS DE CORTE
// ============================================================================
class Conectividad {
private:
    struct AristaFlujo {
        int destino;
        int rev;
        int cap;
    };

    static bool corteMinimoST(const Grafo& G, int s, int t, int limite, vector<int>& corteSalida) {
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        int totalNodos = 2 * n;
        int fuente = 2 * s + 1;
        int sumidero = 2 * t;
        const int INF = n + 1;

        vector<vector<AristaFlujo>> red(totalNodos);
        auto agregarArista = [&](int u, int v, int cap) {
            int ru = (int)red[v].size();
            int rv = (int)red[u].size();
            red[u].push_back({v, ru, cap});
            red[v].push_back({u, rv, 0});
        };

        for (int v = 0; v < n; v++) {
            if (v != s && v != t) {
                agregarArista(2 * v, 2 * v + 1, 1);
            }
        }
        for (int u = 0; u < n; u++) {
            for (int v = u + 1; v < n; v++) {
                if (adj[u][v] != 0) {
                    agregarArista(2 * u + 1, 2 * v, INF);
                    agregarArista(2 * v + 1, 2 * u, INF);
                }
            }
        }

        int flujo = 0;
        vector<int> padreNodo(totalNodos);
        vector<int> padreArista(totalNodos);
        vector<int> cola;
        cola.reserve(totalNodos);

        while (flujo < limite) {
            verificarTiempo();
            fill(padreNodo.begin(), padreNodo.end(), -1);
            cola.clear();
            cola.push_back(fuente);
            padreNodo[fuente] = fuente;

            for (size_t qh = 0; qh < cola.size() && padreNodo[sumidero] == -1; qh++) {
                int u = cola[qh];
                for (int i = 0; i < (int)red[u].size(); i++) {
                    const AristaFlujo& e = red[u][i];
                    if (e.cap > 0 && padreNodo[e.destino] == -1) {
                        padreNodo[e.destino] = u;
                        padreArista[e.destino] = i;
                        if (e.destino == sumidero) break;
                        cola.push_back(e.destino);
                    }
                }
            }

            if (padreNodo[sumidero] == -1) break;

            int aumento = INF;
            for (int v = sumidero; v != fuente; v = padreNodo[v]) {
                int u = padreNodo[v];
                aumento = std::min(aumento, red[u][padreArista[v]].cap);
            }
            for (int v = sumidero; v != fuente; v = padreNodo[v]) {
                int u = padreNodo[v];
                int idx = padreArista[v];
                red[u][idx].cap -= aumento;
                red[v][red[u][idx].rev].cap += aumento;
            }
            flujo += aumento;
        }

        if (flujo >= limite) return false;

        corteSalida.clear();
        for (int v = 0; v < n; v++) {
            if (v == s || v == t) continue;
            if (padreNodo[2 * v] != -1 && padreNodo[2 * v + 1] == -1) {
                corteSalida.push_back(v);
            }
        }
        return true;
    }

    static bool buscarCortesRec(const Grafo& G, int inicio, int k, vector<int>& sel,
                                vector<char>& elim, vector<vector<string>>& salida,
                                bool soloPrimero) {
        verificarTiempo();
        int n = G.getNumVertices();
        const auto& verts = G.getVertices();

        if ((int)sel.size() == k) {
            if (OPElementales::desconexoSin(G, elim)) {
                vector<string> corte;
                for (size_t t = 0; t < sel.size(); t++) {
                    corte.push_back(verts[sel[t]]);
                }
                salida.push_back(corte);
                return soloPrimero;
            }
            return false;
        }
        if (n - inicio < k - (int)sel.size()) {
            return false;
        }
        for (int i = inicio; i < n; i++) {
            sel.push_back(i);
            elim[i] = 1;
            bool parar = buscarCortesRec(G, i + 1, k, sel, elim, salida, soloPrimero);
            elim[i] = 0;
            sel.pop_back();
            if (parar) return true;
        }
        return false;
    }

public:
    static bool cutV(const Grafo& G, const string& v) {
        vector<char> elim(G.getNumVertices(), 0);
        int idx = G.buscarIndice(v);
        if (idx != -1) elim[idx] = 1;
        return OPElementales::desconexoSin(G, elim);
    }

    static bool kappa(const Grafo& G) {
        int minG = OPElementales::gradoG(G)[0];
        if (minG < 4) {
            return false;
        }
        int n = G.getNumVertices();
        vector<char> elim(n, 0);
        for (int i = 0; i < n; i++) {
            elim[i] = 1;
            if (OPElementales::desconexoSin(G, elim)) return false;
            for (int j = i + 1; j < n; j++) {
                elim[j] = 1;
                if (OPElementales::desconexoSin(G, elim)) return false;
                verificarTiempo();
                for (int k = j + 1; k < n; k++) {
                    elim[k] = 1;
                    if (OPElementales::desconexoSin(G, elim)) return false;
                    elim[k] = 0;
                }
                elim[j] = 0;
            }
            elim[i] = 0;
        }
        return true;
    }

    static vector<vector<string>> hallarConjuntosDeCorte(const Grafo& G, int k) {
        vector<vector<string>> salida;
        vector<int> sel;
        vector<char> elim(G.getNumVertices(), 0);
        buscarCortesRec(G, 0, k, sel, elim, salida, false);
        return salida;
    }

    static vector<vector<string>> hallarPrimerConjuntoDeCorte(const Grafo& G, int k) {
        vector<vector<string>> salida;
        vector<int> sel;
        vector<char> elim(G.getNumVertices(), 0);
        buscarCortesRec(G, 0, k, sel, elim, salida, true);
        return salida;
    }

    static vector<vector<string>> hallarConjuntoDeCorteMinimo(const Grafo& G,
                                                              bool soloPrimero = true,
                                                              int limiteK = (1 << 30)) {
        int n = G.getNumVertices();
        if (n <= 1 || limiteK <= 0 || OPElementales::esDesconexo(G)) {
            return {};
        }

        const auto& adj = G.getMatriz();
        int vMin = 0;
        int minG = n;
        for (int i = 0; i < n; i++) {
            int deg = 0;
            for (int j = 0; j < n; j++) {
                if (adj[i][j] != 0) deg++;
            }
            if (deg < minG) {
                minG = deg;
                vMin = i;
            }
        }

        int topeK = std::min(minG, limiteK);
        if (topeK <= 0 || minG >= n - 1) {
            return {};
        }

        int mejorK = topeK + 1;
        vector<int> mejorCorte;
        vector<int> cand;

        // Caso 1: cortes que no contienen a vMin (separan vMin de algun t no adyacente)
        for (int t = 0; t < n && mejorK > 1; t++) {
            if (t == vMin || adj[vMin][t] != 0) continue;
            if (corteMinimoST(G, vMin, t, mejorK, cand)) {
                mejorK = (int)cand.size();
                mejorCorte = cand;
            }
        }

        // Caso 2: cortes que contienen a vMin (separan dos vecinos no adyacentes de vMin)
        vector<int> vecinosMin;
        vecinosMin.reserve(minG);
        for (int u = 0; u < n; u++) {
            if (adj[vMin][u] != 0) vecinosMin.push_back(u);
        }
        for (size_t i = 0; i < vecinosMin.size() && mejorK > 1; i++) {
            int u = vecinosMin[i];
            for (size_t j = i + 1; j < vecinosMin.size() && mejorK > 1; j++) {
                int w = vecinosMin[j];
                if (adj[u][w] != 0) continue;
                if (corteMinimoST(G, u, w, mejorK, cand)) {
                    mejorK = (int)cand.size();
                    mejorCorte = cand;
                }
            }
        }

        if (mejorCorte.empty()) {
            return {};
        }
        if (!soloPrimero) {
            return hallarConjuntosDeCorte(G, mejorK);
        }

        const auto& verts = G.getVertices();
        vector<string> corte;
        corte.reserve(mejorCorte.size());
        for (int idx : mejorCorte) {
            corte.push_back(verts[idx]);
        }
        return {corte};
    }
};

// ============================================================================
// 4. PLANARIDAD (ALGORITMO DEMOUCRON-MALGRANGE-PERTUISET - DMP)
// ============================================================================
class Planaridad {
private:
    static vector<int> encontrarCiclo(const Grafo& G) {
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        vector<int> ciclo;
        vector<bool> visitado(n, false);
        vector<int> padre(n, -1);

        for (int start = 0; start < n; start++) {
            if (!visitado[start]) {
                vector<int> pila_nodos;
                vector<int> pila_padres;
                pila_nodos.push_back(start);
                pila_padres.push_back(-1);
                while (!pila_nodos.empty()) {
                    int actual = pila_nodos.back();
                    int p = pila_padres.back();
                    pila_nodos.pop_back();
                    pila_padres.pop_back();
                    if (!visitado[actual]) {
                        visitado[actual] = true;
                        padre[actual] = p;
                        for (int i = 0; i < n; i++) {
                            if (adj[actual][i] != 0) {
                                if (!visitado[i]) {
                                    pila_nodos.push_back(i);
                                    pila_padres.push_back(actual);
                                } else if (i != p) {
                                    int curr = actual;
                                    ciclo.push_back(i);
                                    while (curr != -1 && curr != i) {
                                        ciclo.push_back(curr);
                                        curr = padre[curr];
                                    }
                                    if (curr == i) {
                                        ciclo.push_back(i);
                                        return ciclo;
                                    } else {
                                        ciclo.clear();
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        return ciclo;
    }

    static vector<vector<int>> extraerFragmentos(const Grafo& G, const vector<int>& ciclo) {
        vector<vector<int>> fragmentos;
        if (ciclo.empty()) return fragmentos;

        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        vector<bool> en_ciclo(n, false);
        for (int i = 0; i < (int)ciclo.size(); i++) {
            en_ciclo[ciclo[i]] = true;
        }
        vector<bool> visitado(n, false);
        for (int i = 0; i < n; i++) {
            if (!en_ciclo[i] && !visitado[i]) {
                vector<int> fragmento_actual;
                vector<int> pila;
                pila.push_back(i);
                while (!pila.empty()) {
                    int actual = pila.back();
                    pila.pop_back();
                    if (!visitado[actual]) {
                        visitado[actual] = true;
                        fragmento_actual.push_back(actual);
                        for (int j = 0; j < n; j++) {
                            if (adj[actual][j] != 0 && !en_ciclo[j] && !visitado[j]) {
                                pila.push_back(j);
                            }
                        }
                    }
                }
                fragmentos.push_back(fragmento_actual);
            }
        }
        int n_unicos = (int)ciclo.size() - 1;
        for (int i = 0; i < n_unicos; i++) {
            for (int j = i + 1; j < n_unicos; j++) {
                int u = ciclo[i];
                int v = ciclo[j];
                if (adj[u][v] != 0) {
                    bool es_arista_ciclo = false;
                    for (int k = 0; k < (int)ciclo.size() - 1; k++) {
                        if ((ciclo[k] == u && ciclo[k + 1] == v) ||
                            (ciclo[k] == v && ciclo[k + 1] == u)) {
                            es_arista_ciclo = true;
                            break;
                        }
                    }
                    if (!es_arista_ciclo) {
                        fragmentos.push_back({u, v});
                    }
                }
            }
        }
        return fragmentos;
    }

    static vector<int> obtenerContactos(const Grafo& G, const vector<int>& fragmento, const vector<int>& ciclo) {
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        vector<int> contactos;
        int n_ciclo = (int)ciclo.size() - 1;
        vector<bool> en_ciclo(n, false);
        for (int i = 0; i < n_ciclo; i++) {
            en_ciclo[ciclo[i]] = true;
        }
        bool es_cuerda = true;
        for (int i = 0; i < (int)fragmento.size(); i++) {
            if (!en_ciclo[fragmento[i]]) {
                es_cuerda = false;
                break;
            }
        }
        if (es_cuerda) return fragmento;

        vector<bool> es_contacto(n, false);
        for (int i = 0; i < (int)fragmento.size(); i++) {
            int u = fragmento[i];
            for (int v = 0; v < n; v++) {
                if (adj[u][v] != 0 && en_ciclo[v] && !es_contacto[v]) {
                    es_contacto[v] = true;
                    contactos.push_back(v);
                }
            }
        }
        return contactos;
    }

    static bool seCruzan(const Grafo& G, const vector<int>& cont1, const vector<int>& cont2, const vector<int>& ciclo) {
        if (cont1.size() < 2 || cont2.size() < 2) return false;
        int n_ciclo = (int)ciclo.size() - 1;
        vector<int> pos(G.getNumVertices(), -1);
        for (int k = 0; k < n_ciclo; k++) pos[ciclo[k]] = k;

        int comunes = 0;
        for (int i = 0; i < (int)cont1.size(); i++) {
            for (int j = 0; j < (int)cont2.size(); j++) {
                if (cont1[i] == cont2[j]) comunes++;
            }
        }
        if (comunes >= 3) return true;

        for (int i = 0; i < (int)cont1.size(); i++) {
            for (int j = i + 1; j < (int)cont1.size(); j++) {
                int u = cont1[i];
                int v = cont1[j];
                int pos_u = pos[u], pos_v = pos[v];
                if (pos_u > pos_v) swap(pos_u, pos_v);

                bool toca_reg1 = false;
                bool toca_reg2 = false;
                for (int k = 0; k < (int)cont2.size(); k++) {
                    int w = cont2[k];
                    if (w == u || w == v) continue;
                    int pos_w = pos[w];
                    if (pos_w > pos_u && pos_w < pos_v) {
                        toca_reg1 = true;
                    } else if (pos_w < pos_u || pos_w > pos_v) {
                        toca_reg2 = true;
                    }
                }
                if (toca_reg1 && toca_reg2) return true;
            }
        }
        return false;
    }

    static bool esGrafoConflictosBipartito(const vector<vector<int>>& matrizConflictos) {
        int n = matrizConflictos.size();
        if (n == 0) return true;
        vector<int> color(n, 0);
        for (int i = 0; i < n; i++) {
            if (color[i] == 0) {
                vector<int> pila;
                pila.push_back(i);
                color[i] = 1;
                while (!pila.empty()) {
                    int actual = pila.back();
                    pila.pop_back();
                    for (int j = 0; j < n; j++) {
                        if (matrizConflictos[actual][j] == 1) {
                            if (color[j] == 0) {
                                color[j] = (color[actual] == 1) ? 2 : 1;
                                pila.push_back(j);
                            } else if (color[actual] == color[j]) {
                                return false;
                            }
                        }
                    }
                }
            }
        }
        return true;
    }

    static Grafo construirSubgrafoFragmento(const Grafo& G, const vector<int>& fragmento,
                                            const vector<int>& contactos, const vector<int>& ciclo) {
        const auto& verts = G.getVertices();
        const auto& adj = G.getMatriz();
        Grafo sub;

        for (int i = 0; i < (int)fragmento.size(); i++) {
            sub.addV(verts[fragmento[i]]);
        }
        for (int i = 0; i < (int)contactos.size(); i++) {
            if (sub.buscarIndice(verts[contactos[i]]) == -1) {
                sub.addV(verts[contactos[i]]);
            }
        }
        for (int i = 0; i < (int)fragmento.size(); i++) {
            for (int j = i + 1; j < (int)fragmento.size(); j++) {
                int u = fragmento[i], v = fragmento[j];
                if (adj[u][v] != 0) sub.addA(verts[u], verts[v], adj[u][v]);
            }
        }
        for (int i = 0; i < (int)fragmento.size(); i++) {
            for (int j = 0; j < (int)contactos.size(); j++) {
                int u = fragmento[i], v = contactos[j];
                if (adj[u][v] != 0) sub.addA(verts[u], verts[v], adj[u][v]);
            }
        }
        vector<int> contactos_ordenados;
        for (int i = 0; i < (int)ciclo.size() - 1; i++) {
            for (int j = 0; j < (int)contactos.size(); j++) {
                if (ciclo[i] == contactos[j]) {
                    contactos_ordenados.push_back(contactos[j]);
                }
            }
        }
        if (contactos_ordenados.size() >= 3) {
            for (int i = 0; i < (int)contactos_ordenados.size(); i++) {
                int u = contactos_ordenados[i];
                int v = contactos_ordenados[(i + 1) % contactos_ordenados.size()];
                sub.addA(verts[u], verts[v], 1);
            }
        } else if (contactos_ordenados.size() == 2) {
            sub.addA(verts[contactos_ordenados[0]], verts[contactos_ordenados[1]], 1);
        }
        return sub;
    }

    static vector<int> construirCicloNuevo(const Grafo& G, const vector<int>& ciclo, const vector<int>& fragmento) {
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        int n_ciclo = (int)ciclo.size() - 1;
        int a = ciclo[0];
        int b = ciclo[1];

        vector<bool> en_fragmento(n, false);
        for (int i = 0; i < (int)fragmento.size(); i++) {
            en_fragmento[fragmento[i]] = true;
        }
        vector<bool> visitado(n, false);
        vector<int> padreBFS(n, -1);
        vector<int> cola;
        for (int j = 0; j < n; j++) {
            if (en_fragmento[j] && adj[a][j] != 0) {
                visitado[j] = true;
                cola.push_back(j);
            }
        }
        int cabeza = 0;
        int final_camino = -1;
        while (cabeza < (int)cola.size()) {
            int actual = cola[cabeza++];
            if (adj[actual][b] != 0) {
                final_camino = actual;
                break;
            }
            for (int j = 0; j < n; j++) {
                if (en_fragmento[j] && !visitado[j] && adj[actual][j] != 0) {
                    visitado[j] = true;
                    padreBFS[j] = actual;
                    cola.push_back(j);
                }
            }
        }
        vector<int> camino;
        int curr = final_camino;
        while (curr != -1) {
            camino.push_back(curr);
            curr = padreBFS[curr];
        }
        vector<int> nuevo;
        nuevo.push_back(a);
        for (int i = (int)camino.size() - 1; i >= 0; i--) {
            nuevo.push_back(camino[i]);
        }
        for (int i = 1; i < n_ciclo; i++) {
            nuevo.push_back(ciclo[i]);
        }
        nuevo.push_back(a);
        return nuevo;
    }

    static bool evaluarPlanaridadConCiclo(const Grafo& G, const vector<int>& ciclo) {
        verificarTiempo();
        if (ciclo.empty()) return true;
        vector<vector<int>> fragmentos = extraerFragmentos(G, ciclo);
        if (fragmentos.empty()) return true;

        vector<vector<int>> todosContactos;
        for (int i = 0; i < (int)fragmentos.size(); i++) {
            todosContactos.push_back(obtenerContactos(G, fragmentos[i], ciclo));
        }

        int numFrag = fragmentos.size();
        vector<vector<int>> matrizConflictos(numFrag, vector<int>(numFrag, 0));
        for (int i = 0; i < numFrag; i++) {
            for (int j = i + 1; j < numFrag; j++) {
                if (seCruzan(G, todosContactos[i], todosContactos[j], ciclo)) {
                    matrizConflictos[i][j] = 1;
                    matrizConflictos[j][i] = 1;
                }
            }
        }
        if (!esGrafoConflictosBipartito(matrizConflictos)) {
            return false;
        }

        if (numFrag == 1) {
            bool es_cuerda = true;
            for (int k = 0; k < (int)fragmentos[0].size(); k++) {
                bool en_contactos = false;
                for (int c = 0; c < (int)todosContactos[0].size(); c++) {
                    if (fragmentos[0][k] == todosContactos[0][c]) en_contactos = true;
                }
                if (!en_contactos) es_cuerda = false;
            }
            if (!es_cuerda && (int)todosContactos[0].size() == (int)ciclo.size() - 1) {
                vector<int> cicloNuevo = construirCicloNuevo(G, ciclo, fragmentos[0]);
                return evaluarPlanaridadConCiclo(G, cicloNuevo);
            }
        }

        for (int i = 0; i < numFrag; i++) {
            bool es_cuerda = true;
            for (int k = 0; k < (int)fragmentos[i].size(); k++) {
                bool en_contactos = false;
                for (int c = 0; c < (int)todosContactos[i].size(); c++) {
                    if (fragmentos[i][k] == todosContactos[i][c]) en_contactos = true;
                }
                if (!en_contactos) es_cuerda = false;
            }
            if (!es_cuerda) {
                Grafo subgrafo = construirSubgrafoFragmento(G, fragmentos[i], todosContactos[i], ciclo);
                if (!evaluarPlanaridad(subgrafo)) {
                    return false;
                }
            }
        }
        return true;
    }

public:
    static bool evaluarPlanaridad(const Grafo& G) {
        vector<int> ciclo = encontrarCiclo(G);
        return evaluarPlanaridadConCiclo(G, ciclo);
    }
};

// ============================================================================
// 5. CONDICIONES NECESARIAS Y FILTROS DE PODA
// ============================================================================
class CNecesarias {
private:
    static long double logArbolesGeneradores(const Grafo& G) {
        const int n = G.getNumVertices();
        if (n <= 1) return 0.0L;
        const auto& adj = G.getMatriz();
        const int m = n - 1;
        vector<vector<long double>> L(m, vector<long double>(m, 0.0L));

        for (int i = 0; i < m; i++) {
            int grado = 0;
            for (int j = 0; j < n; j++) {
                if (adj[i][j] != 0) grado++;
            }
            L[i][i] = grado;
            for (int j = 0; j < m; j++) {
                if (i != j && adj[i][j] != 0) L[i][j] = -1.0L;
            }
        }

        long double logDet = 0.0L;
        for (int i = 0; i < m; i++) {
            verificarTiempo();
            int piv = i;
            for (int r = i + 1; r < m; r++) {
                if (fabs(L[r][i]) > fabs(L[piv][i])) piv = r;
            }
            if (fabs(L[piv][i]) < 1e-12L) return -1.0L;
            if (piv != i) swap(L[piv], L[i]);
            logDet += log(fabs(L[i][i]));
            for (int r = i + 1; r < m; r++) {
                long double f = L[r][i] / L[i][i];
                if (f == 0.0L) continue;
                for (int c = i; c < m; c++) L[r][c] -= f * L[i][c];
            }
        }
        return logDet;
    }

    static int emparejamientoMaximo(const Grafo& G, int excluido = -1) {
        const int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        vector<int> pareja(n, -1), padre(n, -1), base(n, 0), cola;
        vector<char> usado(n, 0), flor(n, 0);

        auto lca = [&](int a, int b) {
            vector<char> visto(n, 0);
            while (true) {
                a = base[a];
                visto[a] = 1;
                if (pareja[a] == -1) break;
                a = padre[pareja[a]];
            }
            while (true) {
                b = base[b];
                if (visto[b]) return b;
                b = padre[pareja[b]];
            }
        };
        auto marcarCamino = [&](int v, int b, int hijo) {
            while (base[v] != b) {
                flor[base[v]] = flor[base[pareja[v]]] = 1;
                padre[v] = hijo;
                hijo = pareja[v];
                v = padre[pareja[v]];
            }
        };
        auto buscarCamino = [&](int raiz) -> int {
            fill(usado.begin(), usado.end(), 0);
            fill(padre.begin(), padre.end(), -1);
            for (int i = 0; i < n; i++) base[i] = i;
            usado[raiz] = 1;
            cola.clear();
            cola.push_back(raiz);
            for (size_t qh = 0; qh < cola.size(); qh++) {
                int v = cola[qh];
                for (int to = 0; to < n; to++) {
                    if (to == excluido || adj[v][to] == 0) continue;
                    if (base[v] == base[to] || pareja[v] == to) continue;
                    if (to == raiz || (pareja[to] != -1 && padre[pareja[to]] != -1)) {
                        int bc = lca(v, to);
                        fill(flor.begin(), flor.end(), 0);
                        marcarCamino(v, bc, to);
                        marcarCamino(to, bc, v);
                        for (int i = 0; i < n; i++) {
                            if (flor[base[i]]) {
                                base[i] = bc;
                                if (!usado[i]) {
                                    usado[i] = 1;
                                    cola.push_back(i);
                                }
                            }
                        }
                    } else if (padre[to] == -1) {
                        padre[to] = v;
                        if (pareja[to] == -1) return to;
                        int m = pareja[to];
                        usado[m] = 1;
                        cola.push_back(m);
                    }
                }
            }
            return -1;
        };

        for (int i = 0; i < n; i++) {
            verificarTiempo();
            if (i == excluido || pareja[i] != -1) continue;
            int v = buscarCamino(i);
            while (v != -1) {
                int pv = padre[v], ppv = pareja[pv];
                pareja[v] = pv;
                pareja[pv] = v;
                v = ppv;
            }
        }
        int aristas = 0;
        for (int i = 0; i < n; i++) {
            if (pareja[i] > i) aristas++;
        }
        return aristas;
    }

public:
    static bool refutadoPorParticionBipartita(const Grafo& G) {
        int n = G.getNumVertices();
        if (n == 0) return false;
        const auto& adj = G.getMatriz();
        vector<int> color(n, -1);
        int c0 = 0, c1 = 0;

        vector<int> pila = {0};
        color[0] = 0;
        c0++;

        while (!pila.empty()) {
            int u = pila.back();
            pila.pop_back();
            for (int v = 0; v < n; v++) {
                if (adj[u][v] != 0) {
                    if (color[v] == -1) {
                        color[v] = 1 - color[u];
                        if (color[v] == 0) c0++; else c1++;
                        pila.push_back(v);
                    } else if (color[v] == color[u]) {
                        return false;
                    }
                }
            }
        }
        return c0 != c1;
    }

    static bool refutadoPorAristasForzadas(const Grafo& G) {
        const int n = G.getNumVertices();
        if (n < 3) return false;
        const auto& adj = G.getMatriz();
        vector<vector<char>> disp(n, vector<char>(n, 0));
        vector<vector<char>> forz(n, vector<char>(n, 0));

        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (i != j && adj[i][j] != 0) disp[i][j] = 1;
            }
        }

        bool cambio = true;
        while (cambio) {
            cambio = false;
            verificarTiempo();

            for (int v = 0; v < n; v++) {
                int d = 0, f = 0;
                for (int u = 0; u < n; u++) {
                    if (disp[v][u]) d++;
                    if (forz[v][u]) f++;
                }
                if (d < 2 || f > 2) return true;
                if (d == 2 && f < 2) {
                    for (int u = 0; u < n; u++) {
                        if (disp[v][u] && !forz[v][u]) {
                            forz[v][u] = forz[u][v] = 1;
                            cambio = true;
                        }
                    }
                } else if (f == 2 && d > 2) {
                    for (int u = 0; u < n; u++) {
                        if (disp[v][u] && !forz[v][u]) {
                            disp[v][u] = disp[u][v] = 0;
                            cambio = true;
                        }
                    }
                }
            }

            vector<int> comp(n, -1);
            for (int s = 0; s < n; s++) {
                if (comp[s] != -1) continue;
                vector<int> pila(1, s), miembros;
                comp[s] = s;
                while (!pila.empty()) {
                    int x = pila.back();
                    pila.pop_back();
                    miembros.push_back(x);
                    for (int y = 0; y < n; y++) {
                        if (forz[x][y] && comp[y] == -1) {
                            comp[y] = s;
                            pila.push_back(y);
                        }
                    }
                }
                int tam = (int)miembros.size();
                bool esCiclo = true;
                vector<int> extremos;
                for (size_t t = 0; t < miembros.size(); t++) {
                    int x = miembros[t], f = 0;
                    for (int y = 0; y < n; y++) if (forz[x][y]) f++;
                    if (f > 2) return true;
                    if (f < 2) esCiclo = false;
                    if (f == 1) extremos.push_back(x);
                }
                if (esCiclo) {
                    if (tam < n) return true;
                } else if (extremos.size() == 2 && tam < n) {
                    int a = extremos[0], b = extremos[1];
                    if (disp[a][b] && !forz[a][b]) {
                        disp[a][b] = disp[b][a] = 0;
                        cambio = true;
                    }
                }
            }
        }
        return false;
    }

    static bool condicionArbolesGeneradores(const Grafo& G) {
        const int n = G.getNumVertices();
        if (n < 3) return false;
        if (OPElementales::esCompleto(G)) return true;
        long double lt = logArbolesGeneradores(G);
        if (lt < -0.5L) return false;
        return lt + 1e-7L >= log((long double)n);
    }

    static bool condicionEmparejamiento(const Grafo& G) {
        const int n = G.getNumVertices();
        if (n < 3) return false;
        if (n % 2 == 0) return 2 * emparejamientoMaximo(G, -1) == n;
        for (int v = 0; v < n; v++) {
            if (2 * emparejamientoMaximo(G, v) != n - 1) return false;
        }
        return true;
    }

    static bool durezaEstrategica(const Grafo& G, int tamMax = 3) {
        const int n = G.getNumVertices();
        if (n > 64) return true;
        vector<unsigned long long> adj = OPElementales::mascarasAdyacencia(G);
        const unsigned long long todos = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);

        auto viola = [&](unsigned long long S, int tam) {
            int impares;
            int comp = OPElementales::contarComponentesMascara(adj, todos & ~S, impares);
            return comp > 1 && comp > tam;
        };

        for (int a = 0; a < n; a++) {
            verificarTiempo();
            if (viola(1ULL << a, 1)) return false;
            if (tamMax < 2) continue;
            for (int b = a + 1; b < n; b++) {
                if (viola((1ULL << a) | (1ULL << b), 2)) return false;
                if (tamMax < 3) continue;
                for (int c = b + 1; c < n; c++) {
                    if (viola((1ULL << a) | (1ULL << b) | (1ULL << c), 3)) return false;
                }
            }
        }
        return true;
    }

    static bool dureza(const Grafo& G) {
        int n = G.getNumVertices();
        if (n > LIMITE_EXPONENCIAL) return true;

        vector<unsigned long long> adj = OPElementales::mascarasAdyacencia(G);
        unsigned long long todos = (1ULL << n) - 1ULL;

        for (long long mascara = 1; mascara < (1LL << n); mascara++) {
            verificarTiempo();
            int tamS = __builtin_popcountll(mascara);
            if (2 * tamS >= n) continue;

            int impares;
            int componentes = OPElementales::contarComponentesMascara(adj, todos & ~(unsigned long long)mascara, impares);
            if (componentes > 1 && componentes > tamS) {
                return false;
            }
        }
        return true;
    }

    static bool Tutte1Factor(const Grafo& G) {
        const int n = G.getNumVertices();
        if (n == 0) return true;
        if (n > LIMITE_EXPONENCIAL) return true;

        vector<unsigned long long> adj = OPElementales::mascarasAdyacencia(G);
        const unsigned long long todos = (1ULL << n) - 1ULL;
        const bool par = (n % 2 == 0);
        const int holgura = par ? 0 : 1;

        for (long long mascara = par ? 0 : 1; mascara < (1LL << n); mascara++) {
            verificarTiempo();
            int tam = __builtin_popcountll(mascara);
            if (n - tam <= tam - holgura) continue;
            int q;
            OPElementales::contarComponentesMascara(adj, todos & ~(unsigned long long)mascara, q);
            if (q > tam - holgura) return false;
        }
        return true;
    }
};

// ============================================================================
// 6. CONDICIONES SUFICIENTES DE HAMILTONICIDAD
// ============================================================================
class CSuficientes {
private:
    static void maxIndependenciaRecursivo(const Grafo& G, int v, vector<int>& actual,
                                          int& maxInd, int limite, long long& presupuestoNodos) {
        verificarTiempo();
        if (maxInd > limite) return;
        if (--presupuestoNodos < 0) {
            maxInd = limite + 1;
            return;
        }
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();

        if ((int)actual.size() + (n - v) <= maxInd) return;
        if (v == n) {
            if ((int)actual.size() > maxInd) {
                maxInd = actual.size();
            }
            return;
        }

        bool esIndependiente = true;
        for (int i = 0; i < (int)actual.size(); i++) {
            if (adj[v][actual[i]] != 0) {
                esIndependiente = false;
                break;
            }
        }

        if (esIndependiente) {
            actual.push_back(v);
            maxIndependenciaRecursivo(G, v + 1, actual, maxInd, limite, presupuestoNodos);
            actual.pop_back();
        }
        maxIndependenciaRecursivo(G, v + 1, actual, maxInd, limite, presupuestoNodos);
    }

    static int numeroIndependencia(const Grafo& G, int limite = 1 << 30, long long presupuestoNodos = 200000LL) {
        int maxInd = 0;
        vector<int> actual;
        maxIndependenciaRecursivo(G, 0, actual, maxInd, limite, presupuestoNodos);
        return maxInd;
    }

    static bool tieneGarraK13(const Grafo& G) {
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        vector<int> vecinos;
        vecinos.reserve(n);
        for (int v = 0; v < n; v++) {
            verificarTiempo();
            vecinos.clear();
            for (int u = 0; u < n; u++) {
                if (adj[v][u] != 0) vecinos.push_back(u);
            }
            int deg = (int)vecinos.size();
            if (deg < 3) continue;
            for (int i = 0; i < deg; i++) {
                int a = vecinos[i];
                for (int j = i + 1; j < deg; j++) {
                    int b = vecinos[j];
                    if (adj[a][b] != 0) continue;
                    for (int k = j + 1; k < deg; k++) {
                        int c = vecinos[k];
                        if (adj[a][c] == 0 && adj[b][c] == 0) {
                            return true;
                        }
                    }
                }
            }
        }
        return false;
    }

    static bool buscarRecorridoCerradoDFS(const Grafo& G, int actual, int start, int longitud,
                                          vector<vector<char>>& aristaUsada,
                                          vector<int>& vecesVisitado,
                                          int aristasRestantes, int totalAristas,
                                          long long& presupuestoNodos) {
        verificarTiempo();
        if (--presupuestoNodos < 0) return false;
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();

        if (longitud > 0 && actual == start) {
            if (aristasRestantes == 0) return true;
        }
        if (longitud == totalAristas) return false;

        for (int sig = 0; sig < n; sig++) {
            if (adj[actual][sig] != 0 && !aristaUsada[actual][sig]) {
                aristaUsada[actual][sig] = 1;
                aristaUsada[sig][actual] = 1;

                int nuevasDominadas = 0;
                if (vecesVisitado[sig] == 0) {
                    for (int x = 0; x < n; x++) {
                        if (adj[sig][x] != 0 && vecesVisitado[x] == 0) {
                            nuevasDominadas++;
                        }
                    }
                }

                vecesVisitado[sig]++;
                if (buscarRecorridoCerradoDFS(G, sig, start, longitud + 1, aristaUsada,
                                              vecesVisitado, aristasRestantes - nuevasDominadas,
                                              totalAristas, presupuestoNodos)) {
                    return true;
                }
                vecesVisitado[sig]--;
                aristaUsada[actual][sig] = 0;
                aristaUsada[sig][actual] = 0;
                if (presupuestoNodos < 0) return false;
            }
        }
        return false;
    }

    static bool tieneRecorridoCerradoDominante(const Grafo& G) {
        if (OPElementales::esDesconexo(G)) return false;

        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        int numAristas = 0;
        vector<int> grado(n, 0);

        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (adj[i][j] != 0) {
                    numAristas++;
                    grado[i]++;
                    grado[j]++;
                }
            }
        }
        if (numAristas < 3) return false;

        for (int i = 0; i < n; i++) {
            if (grado[i] == numAristas) return true;
        }

        long long presupuestoNodos = 100000LL;
        for (int start = 0; start < n; start++) {
            if (grado[start] < 2) continue;
            if (presupuestoNodos <= 0) return false;
            vector<vector<char>> aristaUsada(n, vector<char>(n, 0));
            vector<int> vecesVisitado(n, 0);
            vecesVisitado[start] = 1;
            int aristasRestantes = numAristas - grado[start];

            if (buscarRecorridoCerradoDFS(G, start, start, 0, aristaUsada, vecesVisitado,
                                          aristasRestantes, numAristas, presupuestoNodos)) {
                return true;
            }
        }
        return false;
    }

    static bool ampliarClique(const Grafo& G, int u, int v, const vector<int>& cand, int desde,
                              vector<int>& S, vector<vector<char>>& cubierta,
                              vector<int>& cuenta, vector<vector<int>>& cliques, int start_i,
                              long long& presupuestoNodos) {
        verificarTiempo();
        if (--presupuestoNodos < 0) return false;
        const auto& adj = G.getMatriz();
        vector<int> C;
        C.push_back(u);
        C.push_back(v);
        C.insert(C.end(), S.begin(), S.end());

        for (size_t a = 0; a < C.size(); a++) {
            cuenta[C[a]]++;
            for (size_t b = a + 1; b < C.size(); b++) {
                cubierta[C[a]][C[b]] = 1;
                cubierta[C[b]][C[a]] = 1;
            }
        }
        cliques.push_back(C);

        if (particionarCliques(G, cubierta, cuenta, cliques, start_i, presupuestoNodos)) {
            return true;
        }

        cliques.pop_back();
        for (size_t a = 0; a < C.size(); a++) {
            cuenta[C[a]]--;
            for (size_t b = a + 1; b < C.size(); b++) {
                cubierta[C[a]][C[b]] = 0;
                cubierta[C[b]][C[a]] = 0;
            }
        }
        if (presupuestoNodos < 0) return false;

        for (int i = desde; i < (int)cand.size(); i++) {
            int w = cand[i];
            bool compatible = true;
            for (size_t t = 0; t < S.size() && compatible; t++) {
                int x = S[t];
                if (adj[x][w] == 0 || cubierta[x][w]) {
                    compatible = false;
                    break;
                }
            }
            if (!compatible) continue;

            S.push_back(w);
            if (ampliarClique(G, u, v, cand, i + 1, S, cubierta, cuenta, cliques, start_i, presupuestoNodos)) {
                return true;
            }
            S.pop_back();
            if (presupuestoNodos < 0) return false;
        }
        return false;
    }

    static bool particionarCliques(const Grafo& G, vector<vector<char>>& cubierta, vector<int>& cuenta,
                                   vector<vector<int>>& cliques, int start_i, long long& presupuestoNodos) {
        verificarTiempo();
        if (--presupuestoNodos < 0) return false;
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();

        int u = -1, v = -1;
        for (int i = start_i; i < n && u < 0; i++) {
            for (int j = i + 1; j < n; j++) {
                if (adj[i][j] != 0 && !cubierta[i][j]) {
                    u = i;
                    v = j;
                    break;
                }
            }
        }
        if (u < 0) return true;
        if (cuenta[u] >= 2 || cuenta[v] >= 2) return false;

        vector<int> cand;
        for (int w = 0; w < n; w++) {
            if (w == u || w == v || cuenta[w] >= 2) continue;
            if (adj[u][w] != 0 && !cubierta[u][w] &&
                adj[v][w] != 0 && !cubierta[v][w]) {
                cand.push_back(w);
            }
        }

        vector<int> S;
        return ampliarClique(G, u, v, cand, 0, S, cubierta, cuenta, cliques, u, presupuestoNodos);
    }

    static Grafo hallarGrafoLineaInverso(const Grafo& G, bool& existe, vector<pair<string, string>>* extremos = nullptr) {
        Grafo H;
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        existe = false;
        if (extremos) extremos->clear();
        if (tieneGarraK13(G)) {
            return Grafo();
        }

        vector<vector<char>> cubierta(n, vector<char>(n, 0));
        vector<int> cuenta(n, 0);
        vector<vector<int>> cliques;
        long long presupuestoNodos = 100000LL;
        if (!particionarCliques(G, cubierta, cuenta, cliques, 0, presupuestoNodos)) {
            return Grafo();
        }

        vector<vector<int>> enClique(n);
        for (int k = 0; k < (int)cliques.size(); k++) {
            for (int x : cliques[k]) {
                enClique[x].push_back(k);
            }
        }

        for (int k = 0; k < (int)cliques.size(); k++) {
            H.addV("K" + to_string(k));
        }
        vector<pair<string, string>> ext(n);
        int auxiliares = 0;
        for (int x = 0; x < n; x++) {
            string a, b;
            if (enClique[x].size() == 2) {
                a = "K" + to_string(enClique[x][0]);
                b = "K" + to_string(enClique[x][1]);
            } else if (enClique[x].size() == 1) {
                a = "K" + to_string(enClique[x][0]);
                b = "P" + to_string(auxiliares++);
            } else {
                a = "P" + to_string(auxiliares++);
                b = "P" + to_string(auxiliares++);
            }
            H.addV(a);
            H.addV(b);
            H.addA(a, b, 1);
            ext[x] = make_pair(a, b);
        }

        auto compartenExtremo = [](const pair<string, string>& p, const pair<string, string>& q) {
            return p.first == q.first || p.first == q.second ||
                   p.second == q.first || p.second == q.second;
        };
        for (int x = 0; x < n; x++) {
            for (int y = x + 1; y < n; y++) {
                bool mismaArista =
                    (ext[x].first == ext[y].first && ext[x].second == ext[y].second) ||
                    (ext[x].first == ext[y].second && ext[x].second == ext[y].first);
                if (mismaArista) return Grafo();
                bool adyacentesEnG = adj[x][y] != 0;
                if (adyacentesEnG != compartenExtremo(ext[x], ext[y])) return Grafo();
            }
        }

        existe = true;
        if (extremos) *extremos = ext;
        return H;
    }

public:
    static bool Dirac(const Grafo& G) {
        int n = G.getNumVertices();
        if (n <= 2) return false;
        vector<int> g = OPElementales::gradosTodos(G);
        for (int i = 0; i < n; i++) {
            if (2 * g[i] < n) return false;
        }
        return true;
    }

    static bool Ore(const Grafo& G) {
        int n = G.getNumVertices();
        if (n <= 2) return false;
        const auto& adj = G.getMatriz();
        vector<int> g = OPElementales::gradosTodos(G);
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (adj[i][j] == 0 && g[i] + g[j] < n) {
                    return false;
                }
            }
        }
        return true;
    }

    static bool Chvatal(const Grafo& G) {
        int n = G.getNumVertices();
        if (n <= 2) return false;

        vector<int> ordenados = OPElementales::gradosTodos(G);
        sort(ordenados.begin(), ordenados.end());
        vector<int> d(n + 1, 0);
        for (int i = 1; i <= n; i++) {
            d[i] = ordenados[i - 1];
        }

        for (int i = 1; 2 * i < n; i++) {
            if (d[i] <= i && d[n - i] < n - i) {
                return false;
            }
        }
        return true;
    }

    static bool clausuraBondyChvatal(const Grafo& G) {
        int n = G.getNumVertices();
        if (n <= 2) return false;
        vector<vector<int>> clausura = G.getMatriz();
        vector<int> grado(n, 0);
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (clausura[i][j] != 0) {
                    grado[i]++;
                    grado[j]++;
                }
            }
        }

        bool aristaAnadida;
        do {
            verificarTiempo();
            aristaAnadida = false;
            for (int i = 0; i < n; i++) {
                for (int j = i + 1; j < n; j++) {
                    if (clausura[i][j] == 0 && grado[i] + grado[j] >= n) {
                        clausura[i][j] = 1;
                        clausura[j][i] = 1;
                        grado[i]++;
                        grado[j]++;
                        aristaAnadida = true;
                    }
                }
            }
        } while (aristaAnadida);

        for (int i = 0; i < n; i++) {
            if (grado[i] != n - 1) return false;
        }
        return true;
    }

    static bool teoremaDeTutte(const Grafo& G) {
        int n = G.getNumVertices();
        if (n < 5) return false;
        const auto& adj = G.getMatriz();
        int numAristas = 0;
        for (int i = 0; i < n; i++) {
            int deg = 0;
            for (int j = 0; j < n; j++) {
                if (adj[i][j] != 0) deg++;
            }
            if (deg < 4) return false;
            numAristas += deg;
        }
        numAristas /= 2;
        if (numAristas > 3 * n - 6) return false;
        return Planaridad::evaluarPlanaridad(G) && Conectividad::kappa(G);
    }

    static bool ChvatalErdosDirecto(const Grafo& G) {
        int n = G.getNumVertices();
        if (n < 3) return false;
        if (OPElementales::esDesconexo(G)) return false;

        int delta = OPElementales::gradoG(G)[0];
        int alfa = numeroIndependencia(G, delta);
        if (alfa > delta) return false;
        if (alfa <= 1) return true;

        double costo = combinaciones(n, alfa - 1) * (double)n * (double)n;
        if (costo > PRESUPUESTO_CHVATAL_ERDOS) return false;
        return Conectividad::hallarConjuntoDeCorteMinimo(G, true, alfa - 1).empty();
    }

    static bool Harary_NashWilliams(const Grafo& G) {
        bool existe = false;
        Grafo H = hallarGrafoLineaInverso(G, existe);
        if (!existe) return false;
        return tieneRecorridoCerradoDominante(H);
    }
};

// ============================================================================
// 7. REDUCCIÓN POR MENORES, CAMINOS EN COMPONENTES Y DFS EXACTO
// ============================================================================
class Menores {
private:
    static bool esHamiltonianoDFSRec(const Grafo& G, int actual, int visitados,
                                     vector<char>& visitado) {
        verificarTiempo();
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();

        if (visitados == n) {
            return adj[actual][0] != 0;
        }

        bool esUltimo = (visitados + 1 == n);
        vector<pair<int, int>> vecinosOrdenados;
        vecinosOrdenados.reserve(n);

        for (int v = 0; v < n; v++) {
            if (adj[actual][v] == 0 || visitado[v]) continue;
            if (esUltimo) {
                if (adj[v][0] != 0) return true;
                continue;
            }
            int gradoResidual = 0;
            for (int k = 0; k < n; k++) {
                if (adj[v][k] != 0 && !visitado[k]) gradoResidual++;
            }
            if (gradoResidual == 0) continue;
            vecinosOrdenados.push_back({gradoResidual, v});
        }
        if (esUltimo) return false;

        sort(vecinosOrdenados.begin(), vecinosOrdenados.end());
        for (size_t i = 0; i < vecinosOrdenados.size(); i++) {
            int v = vecinosOrdenados[i].second;
            visitado[v] = 1;

            bool viable = false;
            for (int k = 0; k < n; k++) {
                if (!visitado[k] && adj[0][k] != 0) {
                    viable = true;
                    break;
                }
            }
            if (viable) {
                for (int w = 0; w < n; w++) {
                    if (visitado[w]) continue;
                    int salidas = (adj[w][v] != 0 ? 1 : 0) + (adj[w][0] != 0 ? 1 : 0);
                    for (int k = 0; k < n && salidas < 2; k++) {
                        if (!visitado[k] && adj[w][k] != 0) salidas++;
                    }
                    if (salidas < 2) {
                        viable = false;
                        break;
                    }
                }
            }

            if (viable && esHamiltonianoDFSRec(G, v, visitados + 1, visitado)) {
                return true;
            }
            visitado[v] = 0;
        }
        return false;
    }

    static bool esHamiltonianoDFS(const Grafo& G) {
        int n = G.getNumVertices();
        if (n <= 2) return false;
        vector<char> visitado(n, 0);
        visitado[0] = 1;
        return esHamiltonianoDFSRec(G, 0, 1, visitado);
    }

    static bool encontrarCaminoDFS(const Grafo& G, int indiceActual, int indiceFin,
                                   vector<bool>& visitado, vector<string>& camino) {
        verificarTiempo();
        int n = G.getNumVertices();
        const auto& adj = G.getMatriz();
        const auto& verts = G.getVertices();

        camino.push_back(verts[indiceActual]);
        visitado[indiceActual] = true;

        if ((int)camino.size() == n) {
            if (indiceActual == indiceFin) return true;
        } else {
            bool esPenultimo = ((int)camino.size() + 1 == n);
            vector<pair<int, int>> vecinosOrdenados;

            for (int j = 0; j < n; j++) {
                if (adj[indiceActual][j] != 0 && !visitado[j]) {
                    if (esPenultimo) {
                        if (j != indiceFin) continue;
                    } else {
                        if (j == indiceFin) continue;
                    }
                    int gradoResidual = 0;
                    for (int k = 0; k < n; k++) {
                        if (adj[j][k] != 0 && !visitado[k]) gradoResidual++;
                    }
                    if (gradoResidual == 0 && !esPenultimo) continue;
                    vecinosOrdenados.push_back({gradoResidual, j});
                }
            }

            sort(vecinosOrdenados.begin(), vecinosOrdenados.end());
            for (size_t i = 0; i < vecinosOrdenados.size(); i++) {
                if (encontrarCaminoDFS(G, vecinosOrdenados[i].second, indiceFin, visitado, camino)) {
                    return true;
                }
            }
        }
        visitado[indiceActual] = false;
        camino.pop_back();
        return false;
    }

    static vector<string> CaminoHamiltoniano(const Grafo& G, const string& inicio, const string& fin) {
        vector<string> camino;
        int indInicio = G.buscarIndice(inicio);
        int indFin = G.buscarIndice(fin);
        if (indInicio == -1 || indFin == -1) return camino;

        vector<bool> visitado(G.getNumVertices(), false);
        encontrarCaminoDFS(G, indInicio, indFin, visitado, camino);
        return camino;
    }

    static bool caminoEnComponente(const Grafo& G, const Grafo& componente, const string& a, const string& b) {
        const auto& adjG = G.getMatriz();
        const auto& cVerts = componente.getVertices();
        Grafo sub = componente;
        sub.addV(a);
        sub.addV(b);

        int ia = G.buscarIndice(a);
        int ib = G.buscarIndice(b);
        for (int v = 0; v < componente.getNumVertices(); v++) {
            const string& nombre = cVerts[v];
            int idx = G.buscarIndice(nombre);
            if (adjG[ia][idx] != 0) sub.addA(a, nombre, 1);
            if (adjG[ib][idx] != 0) sub.addA(b, nombre, 1);
        }

        if (sub.getNumVertices() + 1 >= G.getNumVertices()) {
            vector<string> camino = CaminoHamiltoniano(sub, a, b);
            return (int)camino.size() == sub.getNumVertices();
        }

        string apice = "w";
        while (sub.buscarIndice(apice) != -1) {
            apice += "_";
        }
        sub.addV(apice);
        sub.addA(apice, a, 1);
        sub.addA(apice, b, 1);
        return esHamiltonianoPorMenores(sub);
    }

    static bool verificarComponenteRecursivo(const Grafo& G, int hueco, const vector<string>& S,
                                             const vector<int>& ordenS, vector<bool>& usada,
                                             const vector<Grafo>& componentes,
                                             vector<vector<vector<int>>>& memo) {
        int k = S.size();
        if (hueco == k) return true;

        int a = ordenS[hueco];
        int b = ordenS[(hueco + 1) % k];
        for (int i = 0; i < (int)componentes.size(); i++) {
            if (usada[i]) continue;
            if (memo[a][b][i] == -1) {
                int ok = caminoEnComponente(G, componentes[i], S[a], S[b]) ? 1 : 0;
                memo[a][b][i] = ok;
                memo[b][a][i] = ok;
            }
            if (memo[a][b][i] == 1) {
                usada[i] = true;
                if (verificarComponenteRecursivo(G, hueco + 1, S, ordenS, usada, componentes, memo)) {
                    return true;
                }
                usada[i] = false;
            }
        }
        return false;
    }

    static bool caminoHamiltonianoRecursivo(const Grafo& G, const vector<string>& S,
                                            const vector<Grafo>& componentes) {
        int k = S.size();
        int m = componentes.size();
        if (k < 2 || k != m) return false;

        vector<vector<vector<int>>> memo(k, vector<vector<int>>(k, vector<int>(m, -1)));
        vector<int> ordenS(k);
        for (int t = 0; t < k; t++) ordenS[t] = t;

        do {
            verificarTiempo();
            vector<bool> usada(m, false);
            if (verificarComponenteRecursivo(G, 0, S, ordenS, usada, componentes, memo)) {
                return true;
            }
        } while (next_permutation(ordenS.begin() + 1, ordenS.end()));
        return false;
    }

public:
    static bool ExisteCaminoHamiltonianoComponentes(const Grafo& G) {
        if (OPElementales::esDesconexo(G)) return false;
        const auto& adj = G.getMatriz();
        vector<vector<string>> cutV = Conectividad::hallarConjuntoDeCorteMinimo(G, !USAR_TODOS_LOS_CORTES_MINIMOS);
        bool huboCorteIgual = false; 
        for (int j = 0; j < (int)cutV.size(); j++) {
            int k = cutV[j].size();
            Grafo aux;
            G.llenaraux(aux);
            for (int s = 0; s < k; s++) {
                aux.eliminarV(cutV[j][s]);
            }
            vector<Grafo> componentes = OPElementales::componentesConexas(aux);
            int m = componentes.size();

            if (m > k) return false;
            if (m < k) continue;
            huboCorteIgual = true; 

            vector<vector<vector<bool>>> factible(k, vector<vector<bool>>(k, vector<bool>(m, false)));
            for (int a = 0; a < k; a++) {
                for (int b = a + 1; b < k; b++) {
                    for (int i = 0; i < m; i++) {
                        Grafo sub = componentes[i];
                        sub.addV(cutV[j][a]);
                        sub.addV(cutV[j][b]);
                        const auto& cVerts = componentes[i].getVertices();
                        for (int v = 0; v < componentes[i].getNumVertices(); v++) {
                            const string& nombre = cVerts[v];
                            int idx = G.buscarIndice(nombre);
                            if (adj[G.buscarIndice(cutV[j][a])][idx] != 0) sub.addA(cutV[j][a], nombre, 1);
                            if (adj[G.buscarIndice(cutV[j][b])][idx] != 0) sub.addA(cutV[j][b], nombre, 1);
                        }
                        vector<string> camino = CaminoHamiltoniano(sub, cutV[j][a], cutV[j][b]);
                        bool ok = ((int)camino.size() == sub.getNumVertices());
                        factible[a][b][i] = ok;
                        factible[b][a][i] = ok;
                    }
                }
            }

            vector<int> ordenS(k);
            for (int t = 0; t < k; t++) ordenS[t] = t;
            bool existe = false;
            do {
                vector<int> ordenC(m);
                for (int t = 0; t < m; t++) ordenC[t] = t;
                do {
                    verificarTiempo();
                    bool todoOk = true;
                    for (int t = 0; t < k; t++) {
                        if (!factible[ordenS[t]][ordenS[(t + 1) % k]][ordenC[t]]) {
                            todoOk = false;
                            break;
                        }
                    }
                    if (todoOk) existe = true;
                } while (!existe && next_permutation(ordenC.begin(), ordenC.end()));
            } while (!existe && next_permutation(ordenS.begin() + 1, ordenS.end()));

            if (!existe) return false;
        }
        if (!huboCorteIgual) return esHamiltonianoDFS(G);  // (3) sin corte con m == k, el teorema no decide
            return true;
    }

    static bool esHamiltonianoPorMenores(const Grafo& G) {
        int n = G.getNumVertices();
        if (n < 3) return false;
        if (OPElementales::esDesconexo(G)) return false;
        if (OPElementales::gradoG(G)[0] < 2) return false;
        if (CSuficientes::clausuraBondyChvatal(G)) return true;
        if (n < 9) return esHamiltonianoDFS(G);

        const auto& adj = G.getMatriz();
        vector<vector<string>> cortes = Conectividad::hallarConjuntoDeCorteMinimo(G, !USAR_TODOS_LOS_CORTES_MINIMOS);
        int mejor = -1;
        int mejorTam = n + 1;
        vector<Grafo> mejoresComponentes;

        for (int j = 0; j < (int)cortes.size(); j++) {
            int k = cortes[j].size();
            Grafo aux;
            G.llenaraux(aux);
            for (int s = 0; s < k; s++) {
                aux.eliminarV(cortes[j][s]);
            }
            vector<Grafo> componentes = OPElementales::componentesConexas(aux);
            int m = componentes.size();
            if (m > k) return false;
            if (m == k) {
                int mayor = 0;
                for (int i = 0; i < m; i++) {
                    if (componentes[i].getNumVertices() > mayor) {
                        mayor = componentes[i].getNumVertices();
                    }
                }
                if (mayor < mejorTam) {
                    mejorTam = mayor;
                    mejor = j;
                    mejoresComponentes = componentes;
                }
            }
        }
        if (mejor == -1) {
            return esHamiltonianoDFS(G);
        }

        const vector<string>& S = cortes[mejor];
        int k = S.size();
        int m = mejoresComponentes.size();

        vector<vector<bool>> toca(k, vector<bool>(m, false));
        for (int s = 0; s < k; s++) {
            int idxS = G.buscarIndice(S[s]);
            for (int i = 0; i < m; i++) {
                const auto& cVerts = mejoresComponentes[i].getVertices();
                for (int v = 0; v < mejoresComponentes[i].getNumVertices(); v++) {
                    if (adj[idxS][G.buscarIndice(cVerts[v])] != 0) {
                        toca[s][i] = true;
                    }
                }
            }
        }
        for (int i = 0; i < m; i++) {
            int contactos = 0;
            for (int s = 0; s < k; s++) {
                if (toca[s][i]) contactos++;
            }
            if (contactos < 2) return false;
        }

        Grafo menor;
        for (int i = 0; i < m; i++) {
            menor.addV("C_" + to_string(i));
        }
        for (int i = 0; i < m; i++) {
            for (int j = i + 1; j < m; j++) {
                for (int s = 0; s < k; s++) {
                    if (toca[s][i] && toca[s][j]) {
                        menor.addA("C_" + to_string(i), "C_" + to_string(j), 1);
                        break;
                    }
                }
            }
        }
        if (m >= 3 && !esHamiltonianoPorMenores(menor)) {
            return false;
        }

        return caminoHamiltonianoRecursivo(G, S, mejoresComponentes);
    }
};

// ============================================================================
// 8. SISTEMA INTEGRADOR DE HAMILTONICIDAD
// ============================================================================
class SistemaHamiltoniano {
public:
    static ResultadoHamiltoniano evaluar(const Grafo& G) {
        int n = G.getNumVertices();
        const auto& verts = G.getVertices();

        if (n < 3)
            return {false, "Filtro: Vertices < 3"};
        if (OPElementales::esDesconexo(G))
            return {false, "Filtro: Grafo Desconexo"};
        if (OPElementales::gradoG(G)[0] < 2)
            return {false, "Filtro: Grado Minimo < 2"};
        if (CNecesarias::refutadoPorParticionBipartita(G))
            return {false, "Filtro: Partición Bipartita"};
        for (int v = 0; v < n; v++) {
            if (Conectividad::cutV(G, verts[v]))
                return {false, "Filtro: Vertice de Corte"};
        }

        // Condiciones necesarias polinomicas (poda rapida antes de teoremas costosos)
        if (CNecesarias::refutadoPorAristasForzadas(G))
            return {false, "Refutacion: Aristas Forzadas (Grado 2)"};
        if (!CNecesarias::condicionArbolesGeneradores(G))
            return {false, "Refutacion: Arboles Generadores (tau < n)"};
        if (n > LIMITE_EXPONENCIAL && !CNecesarias::condicionEmparejamiento(G))
            return {false, "Refutacion: Sin Emparejamiento Perfecto"};
        if (!CNecesarias::durezaEstrategica(G, 3))
            return {false, "Refutacion: Tenacidad Estrategica (|S| <= 3)"};

        // Condiciones suficientes
        if (CSuficientes::Dirac(G))
            return {true, "Teorema: Dirac"};
        if (CSuficientes::Ore(G))
            return {true, "Teorema: Ore"};
        if (CSuficientes::Chvatal(G))
            return {true, "Teorema: Chvatal"};
        if (CSuficientes::teoremaDeTutte(G))
            return {true, "Teorema: Tutte (Planar 4-conexo)"};
        if (CSuficientes::clausuraBondyChvatal(G))
            return {true, "Teorema: Bondy-Chvatal"};
        if (CSuficientes::ChvatalErdosDirecto(G))
            return {true, "Teorema: Chvatal-Erdos"};
        if (CSuficientes::Harary_NashWilliams(G))
            return {true, "Teorema: Harary-Nash-Williams"};

        // Condiciones necesarias exponenciales (para n <= LIMITE_EXPONENCIAL)
        if (!CNecesarias::Tutte1Factor(G))
            return {false, "Refutacion: Tutte 1-Factor"};
        if (!CNecesarias::dureza(G))
            return {false, "Refutacion: Dureza (Toughness < 1)"};
        if (n < 9) {
            bool esHC = Menores::ExisteCaminoHamiltonianoComponentes(G);
            return {esHC, esHC ? "Analisis: Camino Componentes (n < 9, TRUE)"
                               : "Refutacion: Camino Componentes (n < 9)"};
        }

        bool esH = Menores::esHamiltonianoPorMenores(G);
        return {esH, esH ? "Analisis: Menores / DFS (TRUE)" : "Analisis: Menores / DFS (FALSE)"};
    }
};

// ============================================================================
// CARGA DE BASE DE DATOS Y BENCHMARK PARALELO
// ============================================================================
namespace fs = std::filesystem;

struct GraphRecord {
    string graphName;
    string sourceFile;
    string g6String;
    Grafo graphObject;

    GraphRecord(string name, string source, string g6, Grafo g)
        : graphName(name), sourceFile(source), g6String(g6), graphObject(g) {}
};

class DatabaseLoader {
private:
    string databasePath;
    vector<GraphRecord> allGraphs;

    void processFile(const string& filepath) {
        ifstream file(filepath);
        if (!file.is_open()) {
            cerr << "No se pudo abrir el archivo: " << filepath << "\n";
            return;
        }

        string filename = fs::path(filepath).filename().string();
        string filenameWithoutExt = fs::path(filepath).stem().string();
        string line;
        int lineNumber = 0;
        int graphsLoaded = 0;

        cout << "Cargando archivo: " << filename << " ... ";
        while (getline(file, line)) {
            lineNumber++;
            while (!line.empty() && (line.back() == '\r' || line.back() == ' ' || line.back() == '\t')) {
                line.pop_back();
            }
            if (line.empty() || line[0] == '#') continue;

            try {
                string graphName = filenameWithoutExt + "_grafo_" + to_string(lineNumber);
                Grafo g;
                g.cargarDesdeGraph6(line, graphName);
                allGraphs.emplace_back(graphName, filename, line, g);
                graphsLoaded++;
            } catch (const exception& e) {
                cerr << "\n  -> Error parseando línea " << lineNumber << " en " << filename << ": " << e.what();
            }
        }
        file.close();
        cout << graphsLoaded << " grafos cargados.\n";
    }

public:
    DatabaseLoader(const string& path) : databasePath(path) {}

    void loadAllFiles() {
        allGraphs.clear();
        if (!fs::exists(databasePath) || !fs::is_directory(databasePath)) {
            cerr << "Error: El directorio '" << databasePath << "' no existe o no es válido.\n";
            return;
        }

        vector<string> rutas;
        for (const auto& entry : fs::directory_iterator(databasePath)) {
            if (entry.is_regular_file() && entry.path().extension() == ".g6") {
                rutas.push_back(entry.path().string());
            }
        }
        sort(rutas.begin(), rutas.end());
        for (const string& ruta : rutas) {
            processFile(ruta);
        }
        cout << "Carga completa. Total de grafos procesados: " << allGraphs.size() << "\n";
    }

    const vector<GraphRecord>& getGraphs() const {
        return allGraphs;
    }
};

static bool archivoEsNoHamiltoniano(const string& sourceFile) {
    return sourceFile.rfind("NH", 0) == 0;
}

struct ResultadoEval {
    int estado = -1;
    long long ms = 0;
    string error;
    string metodo = "N/A";
};

struct ErrorClasificacion {
    string nombre;
    string g6;
    string metodo;
};

static void reportarErrores(const string& titulo, const string& etiqueta,
                            const vector<ErrorClasificacion>& lista,
                            std::ofstream& archivo, size_t maxDetalle = 20) {
    if (lista.empty()) return;

    std::map<string, int> porMetodo;
    for (const auto& e : lista) porMetodo[e.metodo]++;

    std::cout << "\n>>> " << titulo << " (" << lista.size() << "):\n";
    std::cout << "    Desglose por metodo que tomo la decision:\n";
    for (const auto& par : porMetodo) {
        std::cout << "      " << std::setw(40) << std::left << par.first << " | " << par.second << "\n";
    }
    std::cout << "    Detalle:\n";
    for (size_t i = 0; i < std::min(maxDetalle, lista.size()); i++) {
        std::cout << "      - " << std::setw(28) << std::left << lista[i].nombre
                  << " [" << lista[i].metodo << "]\n";
    }
    if (lista.size() > maxDetalle) {
        std::cout << "      ... y " << (lista.size() - maxDetalle) << " mas (lista completa en 'errores_clasificacion.txt').\n";
    }

    if (archivo.is_open()) {
        for (const auto& e : lista) {
            archivo << etiqueta << "\t" << e.nombre << "\t" << e.metodo << "\t" << e.g6 << "\n";
        }
    }
}

int main(int argc, char** argv) {
    unsigned int numHilos = std::thread::hardware_concurrency();
    if (numHilos == 0) numHilos = 1;
    if (argc >= 2) {
        int pedido = atoi(argv[1]);
        if (pedido > 0) numHilos = pedido;
    }

    string rutaDB = (argc >= 3) ? argv[2] : "./basededatos";
    long long timeoutMs = (argc >= 4) ? atoll(argv[3]) : 3000;

    DatabaseLoader loader(rutaDB);
    loader.loadAllFiles();

    const auto& grafos = loader.getGraphs();
    if (grafos.empty()) {
        std::cout << "No hay grafos para evaluar.\n";
        return 0;
    }

    const int grafosTotales = grafos.size();
    if ((int)numHilos > grafosTotales) numHilos = grafosTotales;

    std::cout << "\n=========================================================\n";
    std::cout << " INICIANDO VERIFICACION MASIVA DEL SISTEMA EXPERTO \n";
    std::cout << " Hilos de ejecucion: " << numHilos << "\n";
    if (timeoutMs > 0) std::cout << " Timeout por grafo:  " << timeoutMs << " ms\n";
    std::cout << "=========================================================\n";

    vector<ResultadoEval> resultados(grafosTotales);
    std::atomic<int> siguiente(0);
    std::atomic<int> terminados(0);
    std::mutex mtxSalida;
    vector<string> grafosTimeOutG6;

    auto inicioTiempoTotal = std::chrono::high_resolution_clock::now();

    auto trabajador = [&]() {
        while (true) {
            int idx = siguiente.fetch_add(1);
            if (idx >= grafosTotales) break;

            const GraphRecord& record = grafos[idx];
            ResultadoEval& res = resultados[idx];

            const Grafo& g_prueba = record.graphObject;
            bool esHamiltonianoReal = !archivoEsNoHamiltoniano(record.sourceFile);
            bool esHamiltonianoSistema = false;

            auto startGrafo = std::chrono::high_resolution_clock::now();
            if (timeoutMs > 0) fijarLimiteMs(timeoutMs); else quitarLimiteTiempo();

            try {
                ResultadoHamiltoniano resH = SistemaHamiltoniano::evaluar(g_prueba);
                esHamiltonianoSistema = resH.esHamiltoniano;
                res.metodo = resH.metodo;
            } catch (const TiempoAgotado&) {
                res.estado = 4;
                res.metodo = "TIMEOUT";
                std::lock_guard<std::mutex> lock(mtxSalida);
                grafosTimeOutG6.push_back(record.g6String);
            } catch (const std::exception& e) {
                res.estado = 3;
                res.error = e.what();
                res.metodo = "CRASH";
            }
            quitarLimiteTiempo();

            auto endGrafo = std::chrono::high_resolution_clock::now();
            res.ms = std::chrono::duration_cast<std::chrono::milliseconds>(endGrafo - startGrafo).count();

            if (res.estado != 3 && res.estado != 4) {
                if (esHamiltonianoSistema == esHamiltonianoReal) res.estado = 0;
                else if (esHamiltonianoSistema)                  res.estado = 1;
                else                                             res.estado = 2;
            }

            int hechos = ++terminados;
            std::lock_guard<std::mutex> lock(mtxSalida);
            std::cout << "(" << hechos << "/" << grafosTotales << ") "
                      << std::setw(25) << std::left << record.graphName
                      << " [|V|=" << std::setw(3) << g_prueba.getNumVertices() << "] "
                      << std::setw(35) << std::left << ("[" + res.metodo + "]") << " ... ";
            switch (res.estado) {
                case 0: std::cout << "OK (" << res.ms << " ms)\n"; break;
                case 1: std::cout << "ERROR [Falso Positivo] (" << res.ms << " ms)\n"; break;
                case 2: std::cout << "ERROR [Falso Negativo] (" << res.ms << " ms)\n"; break;
                case 4: std::cout << "TIMEOUT (" << res.ms << " ms)\n"; break;
                default: std::cout << "CRASH (" << res.error << ")\n"; break;
            }
            std::cout << std::flush;
        }
    };

    vector<std::thread> hilos;
    for (unsigned int t = 0; t < numHilos; t++) hilos.emplace_back(trabajador);
    for (auto& h : hilos) h.join();

    auto finTiempoTotal = std::chrono::high_resolution_clock::now();
    auto duracionTotalS = std::chrono::duration_cast<std::chrono::seconds>(finTiempoTotal - inicioTiempoTotal).count();

    int aciertosTotales = 0, falsosPositivos = 0, falsosNegativos = 0, erroresEjecucion = 0, timeouts = 0;
    std::vector<ErrorClasificacion> listaFalsosPositivos, listaFalsosNegativos;
    for (int i = 0; i < grafosTotales; i++) {
        switch (resultados[i].estado) {
            case 0: aciertosTotales++; break;
            case 1:
                falsosPositivos++;
                listaFalsosPositivos.push_back({grafos[i].graphName, grafos[i].g6String, resultados[i].metodo});
                break;
            case 2:
                falsosNegativos++;
                listaFalsosNegativos.push_back({grafos[i].graphName, grafos[i].g6String, resultados[i].metodo});
                break;
            case 4: timeouts++; break;
            default: erroresEjecucion++; break;
        }
    }

    int grafosEvaluados = grafosTotales - erroresEjecucion - timeouts;
    double precision = (grafosEvaluados > 0)
        ? (static_cast<double>(aciertosTotales) / grafosEvaluados) * 100.0
        : 0.0;

    std::cout << "\n================= REPORTE DE PRECISION =================\n";
    std::cout << "Grafos procesados:     " << grafosEvaluados << "\n";
    std::cout << "Aciertos correctos:    " << aciertosTotales << "\n";
    std::cout << "Falsos Positivos:      " << falsosPositivos << "\n";
    std::cout << "Falsos Negativos:      " << falsosNegativos << "\n";
    std::cout << "Errores (Crash):       " << erroresEjecucion << "\n";
    std::cout << "Timeouts (excluidos):  " << timeouts << "\n";
    std::cout << "--------------------------------------------------------\n";
    std::cout << "PRECISION GLOBAL:      " << std::fixed << std::setprecision(2) << precision << " %\n";
    std::cout << "Hilos usados:          " << numHilos << "\n";
    std::cout << "Tiempo total de test:  " << duracionTotalS << " segundos\n";
    std::cout << "=========================================================\n";

    if (!grafosTimeOutG6.empty()) {
        std::cout << "\n>>> Guardando " << grafosTimeOutG6.size() << " grafos (TIMEOUT) en 'timeouts.g6'..." << std::endl;
        std::ofstream fileOut("timeouts.g6");
        if (fileOut.is_open()) {
            for (const string& g6 : grafosTimeOutG6) fileOut << g6 << "\n";
            fileOut.close();
            std::cout << ">>> Guardado exitoso.\n";
        } else {
            std::cout << ">>> ERROR: No se pudo crear el archivo 'timeouts.g6'.\n";
        }
    }

    if (!listaFalsosPositivos.empty() || !listaFalsosNegativos.empty()) {
        std::ofstream archivoErrores("errores_clasificacion.txt");
        if (archivoErrores.is_open()) {
            archivoErrores << "tipo\tgrafo\tmetodo\tg6\n";
        } else {
            std::cout << "\n>>> AVISO: no se pudo crear 'errores_clasificacion.txt'.\n";
        }
        reportarErrores("LISTA DE FALSOS POSITIVOS (Sistema dijo H, pero era NH)",
                        "FALSO_POSITIVO", listaFalsosPositivos, archivoErrores);
        reportarErrores("LISTA DE FALSOS NEGATIVOS (Sistema dijo NH, pero era H)",
                        "FALSO_NEGATIVO", listaFalsosNegativos, archivoErrores);
    }

    std::map<std::string, int> conteoMetodos;
    for (int i = 0; i < grafosTotales; i++) {
        if (resultados[i].estado != 3 && resultados[i].estado != 4) {
            conteoMetodos[resultados[i].metodo]++;
        }
    }

    std::cout << "\n================ CONTEO DE METODOS DECISORES ================\n";
    std::cout << std::setw(40) << std::left << "Método / Teorema Aplicado" << " | " << "Grafos Resueltos\n";
    std::cout << "--------------------------------------------------------\n";
    for (const auto& pair : conteoMetodos) {
        std::cout << std::setw(40) << std::left << pair.first << " | " << pair.second << "\n";
    }
    std::cout << "=========================================================\n";
    return 0;
}