#ifndef GRAPH_H
#define GRAPH_H

#include <cstdint>
#include <vector>

namespace estimator {

	class Edge {
	public:
		Edge(uint32_t from, uint32_t to, float cost) : from(from), to(to), cost(cost) {}

		uint32_t from, to;
		float cost;
	};

	class Graph {
	public:
		Graph(uint32_t size) : edges(size) {}

		void addEdge(uint32_t from, uint32_t to, float cost) {
			edges[from].push_back(Edge(from, to, cost));
			edges[to].push_back(Edge(to, from, cost));
		}

		const std::vector<Edge>& getNeighbors(uint32_t index) const {
			return edges[index];
		}

	private:
		std::vector<std::vector<Edge> > edges;
	};

}

#endif
