# Cascaded System for Hamiltonian Cycles

A high-performance algorithmic decision engine built from scratch in C++17. This system tackles the NP-complete Hamiltonian cycle problem using a cascaded approach: it first evaluates polynomial conditions and graph theorems, reserving exact search and apex-vertex decomposition only for the most complex instances.

### Stack & Performance
- **Language:** C++17 (Standard Library only, using GCC/Clang bit intrinsics `__builtin_ctzll` / `__builtin_popcountll`)
- **Concurrency:** Multi-threaded evaluation (`std::thread`, `std::atomic`) with per-graph timeout control
- **Benchmark (12 threads, 3,000 ms timeout):** 20,244 graphs evaluated (19,654 unique); **20,155 decided (99.56%)** in **42 s** with **100.00% precision** and zero false positives/negatives (**89 timeouts** — 0.44% — saved to `timeouts.g6` and excluded from precision). *(Initial paper baseline at commit `2a06412`: 17,674 decided / 87.30%, 2,570 timeouts, 801 s.)*

# Sistema en Cascada para Ciclos Hamiltonianos

Un motor de decisión algorítmica de alto rendimiento construido desde cero en C++17. Este sistema resuelve el problema del ciclo hamiltoniano (NP-completo) aplicando un enfoque en cascada: evalúa primero condiciones polinomiales y teoremas de grafos, reservando la búsqueda exacta y la descomposición por vértices ápice solo para las instancias más complejas.

### Características Principales / Key Features
* **C++17 Puro (Zero External Graph Libraries):** Implementación de la matriz de adyacencia, decodificador `.g6` y algoritmos desde cero usando únicamente la biblioteca estándar (e intrínsecas de bits de GCC/Clang).
* **Filtros Estructurales:** Evaluación matemática en tiempo polinomial ($O(1)$ a $O(n^5)$).
* **Descomposición Exacta:** Reducción del grafo mediante conjuntos de corte mínimos por flujo máximo (teorema de Menger) y lema del ápice.
* **Precisión Matemática:** **100.00% de exactitud** verificada sobre **20,155 instancias decididas (99.56% de 20,244 grafos evaluados en 42 s con 12 hilos y límite de 3,000 ms; 89 timeouts guardados en `timeouts.g6` y excluidos de la métrica de precisión)**, sin falsos positivos ni falsos negativos. *(Línea base del envío inicial en el commit `2a06412`: 17,674 decididos / 87.30%, 2,570 timeouts, 801 s.)*

---
