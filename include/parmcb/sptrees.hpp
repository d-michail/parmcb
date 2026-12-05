#ifndef PARMCB_SPTREES_HPP_
#define PARMCB_SPTREES_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <iostream>

#include <boost/throw_exception.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/property_map/function_property_map.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/graph/graph_concepts.hpp>
#include <boost/graph/graph_utility.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/serialization/vector.hpp>

#include <parmcb/config.hpp>
#include <parmcb/detail/lex_dijkstra.hpp>
#include <parmcb/detail/util.hpp>

#include <parmcb/forestindex.hpp>
#include <parmcb/spvecgf2.hpp>

#include <algorithm>
#include <atomic>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <set>
#include <stack>
#include <vector>
#include <functional>
#include <cstdint>
#include <map>

#ifdef PARMCB_HAVE_TBB
#include <tbb/parallel_for.h>
#include <tbb/parallel_reduce.h>
#endif

namespace parmcb {

    template<class Graph, class WeightMap> class SPNode;
    template<class Graph, class WeightMap> class SPTree;
    template<class Graph, class WeightMap, class T> struct SPSubtree;
    template<class Graph, class WeightMap, bool ParallelUsingTBB> class SPTrees;
    template<class Graph, class WeightMap> class CandidateCycle;
    template<class Graph> struct SerializableCandidateCycle;
    template<class Graph, class WeightMap> struct SerializableMinOddCycle;
    template<class Graph, class WeightMap> struct SerializableMinOddCycleMinOp;

    template<class Graph, class WeightMap>
    class SPNode {
    public:
        typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
        typedef typename boost::property_traits<WeightMap>::value_type WeightType;

        SPNode() :
                _vertex(), _parity(false), _weight(WeightType()), _pred(), _has_pred(false) {
        }

        /**
         * The root of a tree, which has no edge to its parent and the weight zero. The weight is the distance of the
         * root from itself, which is always zero, so it is not used.
         */
        SPNode(Vertex vertex, WeightType /* weight */) :
                _vertex(vertex), _parity(false), _weight(WeightType()), _pred(), _has_pred(false) {
        }

        SPNode(Vertex vertex, WeightType weight, const Edge &pred) :
                _vertex(vertex), _parity(false), _weight(weight), _pred(pred), _has_pred(true) {
        }

        void add_child(std::shared_ptr<SPNode<Graph, WeightMap>> c) {
            _children.push_back(c);
        }

        std::vector<std::shared_ptr<SPNode<Graph, WeightMap>>>& children() {
            return _children;
        }

        Vertex& vertex() {
            return _vertex;
        }

        bool& parity() {
            return _parity;
        }

        /**
         * Position of the node in the arrays of a FlatParityForest, which keeps the parities of the nodes of the trees.
         */
        std::uint32_t flat_index() const {
            return _flat_index;
        }

        void set_flat_index(std::uint32_t index) {
            _flat_index = index;
        }

        WeightType& weight() {
            return _weight;
        }

        const Edge& pred() {
            return _pred;
        }

        bool has_pred() {
            return _has_pred;
        }

    private:
        Vertex _vertex;
        bool _parity;
        std::uint32_t _flat_index = 0;
        WeightType _weight;
        Edge _pred;
        bool _has_pred;
        std::vector<std::shared_ptr<SPNode<Graph, WeightMap>>> _children;
    };

    template<class Graph, class WeightMap, class T>
    struct SPSubtree {
        T info;
        std::shared_ptr<SPNode<Graph, WeightMap>> root;

        SPSubtree(T info, std::shared_ptr<SPNode<Graph, WeightMap>> root) :
                info(info), root(root) {
        }
    };

    template<class Graph, class WeightMap>
    class SPTree {
    public:
        typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
        typedef typename boost::graph_traits<Graph>::vertex_iterator VertexIt;
        typedef typename boost::property_map<Graph, boost::vertex_index_t>::type VertexIndexMapType;
        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
        typedef typename boost::property_traits<WeightMap>::value_type WeightType;

        SPTree(std::size_t id, const Graph &g, const VertexIndexMapType& index_map, const WeightMap &weight_map, const Vertex &source) :
                _id(id), _g(g), _weight_map(weight_map), _index_map(index_map), _source(
                        source), _tree_node_map(boost::num_vertices(g)), _first_in_path(boost::num_vertices(g)) {
            initialize();
        }

        SPTree(const SPTree& other) :
            _id(other._id),
            _g(other._g),
            _weight_map(other._weight_map),
            _index_map(other._index_map),
            _source(other._source),
            _root(other._root),
            _tree_node_map(other._tree_node_map),
            _first_in_path(other._first_in_path)
        {}

        // Not assignable: the tree holds const and reference members.
        SPTree& operator=(const SPTree& other) = delete;


        void update_parities(const std::set<Edge> &edges) {
            std::stack<SPSubtree<Graph, WeightMap, bool>> stack;
            stack.emplace(false, _root);

            while (!stack.empty()) {
                SPSubtree<Graph, WeightMap, bool> r = stack.top();
                stack.pop();

                r.root->parity() = r.info;
                for (auto c : r.root->children()) {
                    bool is_signed = edges.find(c->pred()) != edges.end();
                    stack.emplace(SPSubtree<Graph, WeightMap, bool> { static_cast<bool>(r.info ^ is_signed), c });
                }
            }
        }

        const std::shared_ptr<SPNode<Graph, WeightMap>>& node(const Vertex &v) const {
            return _tree_node_map[_index_map[v]];
        }

        const std::shared_ptr<SPNode<Graph, WeightMap>>& root() const {
            return _root;
        }

        /**
         * Remove all the nodes which are not on the path from the root to one of the vertices. The vertices which are
         * not removed keep their nodes, parities and paths, hence the cycles of the edges between them are unchanged.
         * The tree must not be prepared for the fast update of the parities before this.
         */
        void keep_paths_to(const std::vector<Vertex> &vertices) {
            std::vector<std::uint8_t> keep(_tree_node_map.size(), 0);
            keep[_index_map[_source]] = 1;
            for (const Vertex &v : vertices) {
                SPNode<Graph, WeightMap> *n = _tree_node_map[_index_map[v]].get();
                while (n != nullptr && !keep[_index_map[n->vertex()]]) {
                    keep[_index_map[n->vertex()]] = 1;
                    if (!n->has_pred()) {
                        break;
                    }
                    n = _tree_node_map[_index_map[boost::opposite(n->pred(), n->vertex(), _g)]].get();
                }
            }
            // the children first, as the nodes are kept alive by their parents
            for (std::size_t i = 0; i < _tree_node_map.size(); i++) {
                if (_tree_node_map[i] == nullptr || !keep[i]) {
                    continue;
                }
                auto &children = _tree_node_map[i]->children();
                children.erase(std::remove_if(children.begin(), children.end(), [&](const auto &c) {
                    return !keep[_index_map[c->vertex()]];
                }), children.end());
            }
            for (std::size_t i = 0; i < _tree_node_map.size(); i++) {
                if (!keep[i]) {
                    _tree_node_map[i].reset();
                }
            }
        }

        /**
         * The edges of the cycle of an edge e which is not in the tree, as the two paths from the endpoints of e towards
         * the root, without the part of the paths which they share. If the paths start with different edges nothing is
         * removed, and the result is the cycle of the candidate cycles of the tree. If they start with the same edge, the
         * cycle goes through the last vertex which they share, and not through the root.
         *
         * @param source_path the edges from the source of e up to the cycle
         * @param target_path the edges from the target of e up to the cycle
         */
        void cycle_paths(const Edge &e, std::vector<Edge> &source_path, std::vector<Edge> &target_path) const {
            source_path.clear();
            target_path.clear();
            Vertex w = boost::source(e, _g);
            SPNode<Graph, WeightMap> *n = node(w).get();
            while (n->has_pred()) {
                source_path.push_back(n->pred());
                w = boost::opposite(n->pred(), w, _g);
                n = node(w).get();
            }
            w = boost::target(e, _g);
            n = node(w).get();
            while (n->has_pred()) {
                target_path.push_back(n->pred());
                w = boost::opposite(n->pred(), w, _g);
                n = node(w).get();
            }
            while (!source_path.empty() && !target_path.empty() && source_path.back() == target_path.back()) {
                source_path.pop_back();
                target_path.pop_back();
            }
        }

        const Vertex& source() const {
            return _source;
        }

        const Graph& graph() const {
            return _g;
        }

        std::size_t id() const {
            return _id;
        }

        const Vertex first(const Vertex &v) {
            auto vindex = _index_map[v];
            return _first_in_path[vindex];
        }

        template<class EdgeIterator>
        std::vector<CandidateCycle<Graph, WeightMap>> create_candidate_cycles(EdgeIterator begin,
                EdgeIterator end) const {
            // collect tree edges
            std::set<Edge> tree_edges;
            VertexIt vi, viend;
            for (boost::tie(vi, viend) = boost::vertices(_g); vi != viend; ++vi) {
                auto v = *vi;
                auto vindex = _index_map[v];
                std::shared_ptr<SPNode<Graph, WeightMap>> n = _tree_node_map[vindex];
                if (n != nullptr && n->has_pred()) {
                    tree_edges.insert(n->pred());
                }
            }

            // loop over (non-tree) provided edges and create candidate cycles
            std::vector<CandidateCycle<Graph, WeightMap>> cycles;
            for (EdgeIterator it = begin; it != end; it++) {
                Edge e = *it;
                if (tree_edges.find(e) != tree_edges.end()) {
                    continue;
                }

                // non-tree edge
                std::shared_ptr<SPNode<Graph, WeightMap>> v = node(boost::source(e, _g));
                if (v == nullptr) {
                    continue;
                }
                std::shared_ptr<SPNode<Graph, WeightMap>> u = node(boost::target(e, _g));
                if (u == nullptr) {
                    continue;
                }

                if (_first_in_path[_index_map[v->vertex()]] == _first_in_path[_index_map[u->vertex()]]) {
                    // shortest paths start with the same vertex, discard
                    continue;
                }

                WeightType cycle_weight = boost::get(_weight_map, e) + v->weight() + u->weight();
                cycles.emplace_back(_id, e, cycle_weight);
            }
            return cycles;
        }

        std::vector<CandidateCycle<Graph, WeightMap>> create_candidate_cycles() const {
            auto itPair = boost::edges(_g);
            return create_candidate_cycles(itPair.first, itPair.second);
        }

        /**
         * The candidate cycles of the edges outside the tree, also the ones whose two paths to the root start with the
         * same edge, which are marked as degenerate and have the weight of the cycle which does not go through the root.
         * For the other edges the cycles are the ones of create_candidate_cycles().
         */
        template<class EdgeIterator>
        std::vector<CandidateCycle<Graph, WeightMap>> create_candidate_cycles_with_degenerate(EdgeIterator begin,
                EdgeIterator end) const {
            std::vector<CandidateCycle<Graph, WeightMap>> cycles;
            for (EdgeIterator it = begin; it != end; it++) {
                const Edge e = *it;
                const Vertex a = boost::source(e, _g), b = boost::target(e, _g);
                if (a == b) {
                    continue;
                }
                const auto &na = node(a);
                const auto &nb = node(b);
                if (na == nullptr || nb == nullptr) {
                    continue;
                }
                if ((na->has_pred() && na->pred() == e) || (nb->has_pred() && nb->pred() == e)) {
                    continue; // an edge of the tree
                }
                if (_first_in_path[_index_map[a]] != _first_in_path[_index_map[b]]) {
                    cycles.emplace_back(_id, e, boost::get(_weight_map, e) + na->weight() + nb->weight());
                } else {
                    std::vector<Edge> source_path, target_path;
                    cycle_paths(e, source_path, target_path);
                    WeightType weight = boost::get(_weight_map, e);
                    for (const Edge &p : source_path) {
                        weight += boost::get(_weight_map, p);
                    }
                    for (const Edge &p : target_path) {
                        weight += boost::get(_weight_map, p);
                    }
                    cycles.emplace_back(_id, e, weight, true);
                }
            }
            return cycles;
        }

        std::vector<SerializableCandidateCycle<Graph>> create_serializable_candidate_cycles(
                const ForestIndex<Graph> &forest_index) {
            // collect tree edges
            std::set<Edge> tree_edges;
            VertexIt vi, viend;
            for (boost::tie(vi, viend) = boost::vertices(_g); vi != viend; ++vi) {
                auto v = *vi;
                auto vindex = _index_map[v];
                std::shared_ptr<SPNode<Graph, WeightMap>> n = _tree_node_map[vindex];
                if (n != nullptr && n->has_pred()) {
                    tree_edges.insert(n->pred());
                }
            }

            // loop over all non-tree edges and create candidate cycles
            std::vector<SerializableCandidateCycle<Graph>> cycles;
            for (const auto &e : boost::make_iterator_range(boost::edges(_g))) {
                if (tree_edges.find(e) != tree_edges.end()) {
                    continue;
                }

                // non-tree edge
                std::shared_ptr<SPNode<Graph, WeightMap>> v = node(boost::source(e, _g));
                if (v == nullptr) {
                    continue;
                }
                std::shared_ptr<SPNode<Graph, WeightMap>> u = node(boost::target(e, _g));
                if (u == nullptr) {
                    continue;
                }

                if (_first_in_path[_index_map[v->vertex()]] == _first_in_path[_index_map[u->vertex()]]) {
                    // shortest paths start with the same vertex, discard
                    continue;
                }

                cycles.emplace_back(_source, forest_index(e));
            }

            return cycles;
        }

    private:
        const std::size_t _id;
        const Graph &_g;
        const WeightMap &_weight_map;
        const VertexIndexMapType &_index_map;
        const Vertex _source;

        /*
         * Shortest path tree root
         */
        std::shared_ptr<SPNode<Graph, WeightMap>> _root;
        /*
         * Map from vertex to shortest path tree node
         */
        std::vector<std::shared_ptr<SPNode<Graph, WeightMap>>> _tree_node_map;
        /*
         * First vertex in shortest path from root to a vertex.
         */
        std::vector<Vertex> _first_in_path;

        void initialize() {
            // run shortest path
            std::vector<WeightType> dist(boost::num_vertices(_g), (std::numeric_limits<WeightType>::max)());
            boost::function_property_map<parmcb::detail::VertexIndexFunctor<Graph, WeightType>, Vertex, WeightType&> dist_map(
                    parmcb::detail::VertexIndexFunctor<Graph, WeightType>(dist, _index_map));
            std::vector<std::tuple<bool, Edge>> pred(boost::num_vertices(_g), std::make_tuple(false, Edge()));
            boost::function_property_map<parmcb::detail::VertexIndexFunctor<Graph, std::tuple<bool, Edge>>, Vertex,
                    std::tuple<bool, Edge>&> pred_map(
                    parmcb::detail::VertexIndexFunctor<Graph, std::tuple<bool, Edge> >(pred, _index_map));

            lex_dijkstra_fast(_g, _weight_map, _source, dist_map, pred_map);
            PARMCB_COUNT(COUNTER_TREES_BUILT, 1);

            // create tree nodes and mapping
            VertexIt vi, viend;
            for (boost::tie(vi, viend) = boost::vertices(_g); vi != viend; ++vi) {
                auto v = *vi;
                auto vindex = _index_map[v];
                auto p = boost::get(pred_map, v);

                if (v == _source) {
                    _tree_node_map[vindex] = std::make_shared<SPNode<Graph, WeightMap>>(v, dist[vindex]);
                    _root = _tree_node_map[vindex];
                } else if (std::get<0>(p)) {
                    Edge e = std::get<1>(p);
                    _tree_node_map[vindex] = std::make_shared<SPNode<Graph, WeightMap>>(v, dist[vindex], e);
                }
            }

            // link tree nodes
            for (boost::tie(vi, viend) = boost::vertices(_g); vi != viend; ++vi) {
                auto v = *vi;
                auto p = boost::get(pred_map, v);
                if (std::get<0>(p)) {
                    auto e = std::get<1>(p);
                    auto u = boost::opposite(e, v, _g);
                    auto vindex = _index_map[v];
                    auto uindex = _index_map[u];
                    _tree_node_map[uindex]->add_child(_tree_node_map[vindex]);
                }
            }

            // compute first in path
            compute_first_in_path();
        }

        void compute_first_in_path() {
            // raw pointers, as copies of shared pointers are atomic operations
            std::vector<std::pair<SPNode<Graph, WeightMap>*, Vertex>> stack;
            stack.emplace_back(_root.get(), _source);

            while (!stack.empty()) {
                const auto top = stack.back();
                stack.pop_back();
                SPNode<Graph, WeightMap> *node = top.first;
                const Vertex v = node->vertex();
                _first_in_path[_index_map[v]] = node == _root.get() ? v : top.second;
                for (const auto &c : node->children()) {
                    // the first vertex of a child of the root is the child itself
                    stack.emplace_back(c.get(), node == _root.get() ? c->vertex() : top.second);
                }
            }
        }

    };

    template<class Graph, class WeightMap>
    class CandidateCycle {
    public:
        typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
        typedef typename boost::property_traits<WeightMap>::value_type WeightType;

        /**
         * @param degenerate the paths from the endpoints of the edge to the root start with the same edge, and the
         *        cycle is the one which goes through the last vertex which they share, with the weight of that cycle
         */
        CandidateCycle(std::size_t tree, const Edge &e, WeightType weight, bool degenerate = false) :
                _tree(tree), _e(e), _weight(weight), _degenerate(degenerate) {
        }

        CandidateCycle(const CandidateCycle &c) :
                _tree(c._tree), _e(c._e), _weight(c._weight), _degenerate(c._degenerate) {
        }

        CandidateCycle& operator=(const CandidateCycle &other) {
            if (this != &other) {
                _tree = other._tree;
                _e = other._e;
                _weight = other._weight;
                _degenerate = other._degenerate;
            }
            return *this;
        }

        bool degenerate() const {
            return _degenerate;
        }

        std::size_t tree() const {
            return _tree;
        }

        const Edge& edge() const {
            return _e;
        }

        const WeightType& weight() const {
            return _weight;
        }

    private:
        std::size_t _tree;
        Edge _e;
        WeightType _weight;
        bool _degenerate;
    };

    template<class Graph>
    struct SerializableCandidateCycle {
        typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
        typedef typename ForestIndex<Graph>::size_type Edge;

        SerializableCandidateCycle() {
        }

        SerializableCandidateCycle(Vertex v, Edge e) :
                v(v), e(e) {
        }

        template<typename Archive>
        void serialize(Archive &ar, const unsigned) {
            ar & v;
            ar & e;
        }

        Vertex v;
        Edge e;
    };

    template<class Graph, class WeightMap>
    struct SerializableMinOddCycle {
        typedef typename ForestIndex<Graph>::size_type Edge;
        typedef typename boost::property_traits<WeightMap>::value_type WeightType;

        SerializableMinOddCycle() :
                exists(false) {
        }

        SerializableMinOddCycle(std::vector<Edge> edges, WeightType weight, bool exists) :
                edges(edges), weight(weight), exists(exists) {
        }

        SerializableMinOddCycle(const SerializableMinOddCycle<Graph, WeightMap> &c) :
                edges(c.edges), weight(c.weight), exists(c.exists) {
        }

        SerializableMinOddCycle<Graph, WeightMap>& operator=(const SerializableMinOddCycle<Graph, WeightMap> &other) {
            if (this != &other) {
                edges = other.edges;
                weight = other.weight;
                exists = other.exists;
            }
            return *this;
        }

        template<typename Archive>
        void serialize(Archive &ar, const unsigned) {
            ar & edges;
            ar & weight;
            ar & exists;
        }

        std::vector<Edge> edges;
        WeightType weight;
        bool exists;
    };

    template<class Graph, class WeightMap>
    struct SerializableMinOddCycleMinOp {

        const SerializableMinOddCycle<Graph, WeightMap>& operator()(
                const SerializableMinOddCycle<Graph, WeightMap> &lhs,
                const SerializableMinOddCycle<Graph, WeightMap> &rhs) const {
            if (!lhs.exists || !rhs.exists) {
                if (lhs.exists) {
                    return lhs;
                } else {
                    return rhs;
                }
            }
            // both valid, compare
            if (lhs.weight < rhs.weight) {
                return lhs;
            }
            return rhs;
        }

    };

    template<class Graph, class WeightMap>
    class CandidateCycleToSerializableConverter {
    public:
        CandidateCycleToSerializableConverter(const std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                const ForestIndex<Graph> &forest_index) :
                trees(trees), forest_index(forest_index) {
        }

        SerializableCandidateCycle<Graph> operator()(const CandidateCycle<Graph, WeightMap> &cycle) const {
            return SerializableCandidateCycle<Graph>((*trees.at(cycle.tree())).source(), forest_index(cycle.edge()));
        }

    private:
        const std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees;
        const ForestIndex<Graph> &forest_index;
    };

    template<class Graph, class WeightMap>
    class CandidateCycleBuilder {
    public:
        typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
        typedef typename boost::property_traits<WeightMap>::value_type WeightType;

        CandidateCycleBuilder(const Graph &g, const WeightMap &weight_map) :
                g(g), weight_map(weight_map) {
        }

        std::tuple<std::set<Edge>, WeightType, bool> operator()(const std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                const CandidateCycle<Graph, WeightMap> &c, const std::set<Edge> &signed_edges, bool use_weight_limit,
                WeightType weight_limit) const {
            return build(trees, c, signed_edges.find(c.edge()) != signed_edges.end(), use_weight_limit, weight_limit);
        }

    private:
        std::tuple<std::set<Edge>, WeightType, bool> build(
                const std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                const CandidateCycle<Graph, WeightMap> &c, bool edge_is_signed, bool use_weight_limit,
                WeightType weight_limit) const {

            // raw pointers, as copies of shared pointers are atomic operations, which are very slow when many threads
            // use the same nodes
            const SPTree<Graph, WeightMap> &tree = *trees[c.tree()];
            SPNode<Graph, WeightMap> *v = tree.node(boost::source(c.edge(), g)).get();
            SPNode<Graph, WeightMap> *u = tree.node(boost::target(c.edge(), g)).get();

            if (!(v->parity() ^ u->parity() ^ edge_is_signed)) {
                return std::make_tuple(std::set<Edge> { }, 0.0, false);
            }
            return build_odd(trees, c, use_weight_limit, weight_limit);
        }

    public:
        /**
         * The cycle of a candidate which is already known to have an odd intersection with the support vector, in
         * the same way as the operator() does it. The weight limit is used to stop early.
         */
        std::tuple<std::set<Edge>, WeightType, bool> build_odd(
                const std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                const CandidateCycle<Graph, WeightMap> &c, bool use_weight_limit, WeightType weight_limit) const {

            // raw pointers, as copies of shared pointers are atomic operations, which are very slow when many threads
            // use the same nodes
            const SPTree<Graph, WeightMap> &tree = *trees[c.tree()];
            const Edge e = c.edge();
            if (c.degenerate()) {
                return build_degenerate(tree, e, use_weight_limit, weight_limit);
            }
            // odd cycle, validate
            bool valid = true;
            WeightType cycle_weight = boost::get(weight_map, e);
            std::set<Edge> result;
            result.insert(e);

            if (use_weight_limit && cycle_weight > weight_limit) {
                return std::make_tuple(std::set<Edge> { }, 0.0, false);
            }

            // first part
            Vertex w = boost::source(c.edge(), g);
            SPNode<Graph, WeightMap> *ws = tree.node(w).get();
            while (ws->has_pred()) {
                Edge a = ws->pred();
                if (result.insert(a).second == false) {
                    valid = false;
                    break;
                }
                cycle_weight += boost::get(weight_map, a);
                if (use_weight_limit && cycle_weight > weight_limit) {
                    valid = false;
                    break;
                }
                w = boost::opposite(a, w, g);
                ws = tree.node(w).get();
            }

            if (!valid) {
                return std::make_tuple(std::set<Edge> { }, 0.0, false);
            }

            // second part
            w = boost::target(c.edge(), g);
            ws = tree.node(w).get();
            while (ws->has_pred()) {
                Edge a = ws->pred();
                if (result.insert(a).second == false) {
                    valid = false;
                    break;
                }
                cycle_weight += boost::get(weight_map, a);
                if (use_weight_limit && cycle_weight > weight_limit) {
                    valid = false;
                    break;
                }
                w = boost::opposite(a, w, g);
                ws = tree.node(w).get();
            }

            if (!valid) {
                return std::make_tuple(std::set<Edge> { }, 0.0, false);
            }

            return std::make_tuple(result, cycle_weight, true);
        }

    private:

        /*
         * The cycle of a candidate whose two paths share their first edges: the shared part is removed, and the weight
         * is the one of the cycle. The weight limit is only used at the end, as the paths are longer than the cycle.
         */
        std::tuple<std::set<Edge>, WeightType, bool> build_degenerate(const SPTree<Graph, WeightMap> &tree,
                const Edge &e, bool use_weight_limit, WeightType weight_limit) const {
            std::vector<Edge> source_path, target_path;
            tree.cycle_paths(e, source_path, target_path);
            std::set<Edge> result;
            result.insert(e);
            WeightType cycle_weight = boost::get(weight_map, e);
            for (const auto *path : { &source_path, &target_path }) {
                for (const Edge &a : *path) {
                    if (!result.insert(a).second) {
                        return std::make_tuple(std::set<Edge> { }, 0.0, false);
                    }
                    cycle_weight += boost::get(weight_map, a);
                }
            }
            if (use_weight_limit && cycle_weight > weight_limit) {
                return std::make_tuple(std::set<Edge> { }, 0.0, false);
            }
            return std::make_tuple(result, cycle_weight, true);
        }

        const Graph &g;
        const WeightMap &weight_map;
    };

    /**
     * The parities of the nodes of a set of shortest path trees, in arrays which are the same for all the trees. The
     * parity of a node is the parity of the number of signed edges on its path from the root. The nodes of a tree
     * come after their parents, so the update of all the parities is one pass over the arrays, which reads and
     * writes sequentially, instead of one visit of every node through pointers. Every node keeps its position in the
     * arrays. The trees must not change after the forest is made.
     */
    template<class Graph, class WeightMap>
    class FlatParityForest {
    public:
        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;

        /**
         * @param trees the trees
         * @param edge_id function which returns the id of an edge, a number from zero to the number of edges minus one
         * @param num_edges the number of edges, which is also the id of an edge flag which is never set, used by roots
         */
        template<class EdgeId>
        FlatParityForest(const std::vector<std::shared_ptr<SPTree<Graph, WeightMap>>> &trees, const EdgeId &edge_id,
                std::size_t num_edges) {
            _tree_begin.reserve(trees.size() + 1);
            for (const auto &tree : trees) {
                _tree_begin.push_back(static_cast<std::uint32_t>(_parent.size()));
                // a node is visited after its parent
                std::stack<std::pair<SPNode<Graph, WeightMap>*, std::size_t>> stack;
                stack.emplace((*tree).root().get(), _parent.size());
                while (!stack.empty()) {
                    auto top = stack.top();
                    stack.pop();
                    if (_parent.size() >= (std::numeric_limits<std::uint32_t>::max)()) {
                        throw std::length_error("too many nodes in the shortest path trees");
                    }
                    const std::size_t position = _parent.size();
                    top.first->set_flat_index(static_cast<std::uint32_t>(position));
                    // a root is its own parent with a flag which is never set, so its parity stays zero
                    _parent.push_back(static_cast<std::uint32_t>(top.second));
                    _pred_id.push_back(
                            top.first->has_pred() ? static_cast<std::uint32_t>(edge_id(top.first->pred())) :
                                    static_cast<std::uint32_t>(num_edges));
                    for (auto &c : top.first->children()) {
                        stack.emplace(c.get(), position);
                    }
                }
            }
            _tree_begin.push_back(static_cast<std::uint32_t>(_parent.size()));
            _parity.assign(_parent.size(), 0);
        }

        /**
         * Update the parities of the trees from first to last (excluded).
         *
         * @param signed_flags for every edge id one if the edge is signed, and a last element which is zero
         */
        void update(const std::vector<std::uint8_t> &signed_flags, std::size_t first, std::size_t last) {
            const std::uint32_t *parent = _parent.data();
            const std::uint32_t *pred = _pred_id.data();
            const std::uint8_t *flags = signed_flags.data();
            std::uint8_t *parity = _parity.data();
            const std::size_t end = _tree_begin[last];
            for (std::size_t i = _tree_begin[first]; i < end; i++) {
                parity[i] = parity[parent[i]] ^ flags[pred[i]];
            }
        }

        void update(const std::vector<std::uint8_t> &signed_flags) {
            update(signed_flags, 0, num_trees());
        }

        std::size_t num_trees() const {
            return _tree_begin.size() - 1;
        }

        bool parity(std::uint32_t index) const {
            return _parity[index] != 0;
        }

    private:
        std::vector<std::uint32_t> _tree_begin;
        std::vector<std::uint32_t> _parent;
        std::vector<std::uint32_t> _pred_id;
        std::vector<std::uint8_t> _parity;
    };

    template<class Graph, class WeightMap, bool ParallelUsingTBB>
    class ShortestOddCycleLookup {
    public:
        typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;
        typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;
        typedef typename boost::property_traits<WeightMap>::value_type WeightType;

        ShortestOddCycleLookup(const Graph &g, const WeightMap &weight_map,
                std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees,
                std::vector<parmcb::CandidateCycle<Graph, WeightMap>> &cycles, bool sorted_cycles) :
                g(g), weight_map(weight_map), candidate_cycle_builder(g, weight_map), trees(trees), cycles(cycles), sorted_cycles(
                        sorted_cycles) {
            // Number the edges, and prepare the trees and the candidate cycles to use the numbers, so that the signed
            // edges of a support vector are found with flags, instead of with a set of edges for every node.
            std::map<Edge, std::size_t> edge_ids;
            typename boost::graph_traits<Graph>::edge_iterator ei, eend;
            for (boost::tie(ei, eend) = boost::edges(g); ei != eend; ++ei) {
                const std::size_t id = edge_ids.size();
                edge_ids.emplace(*ei, id);
            }
            // one more flag, which is never set
            signed_flags.assign(edge_ids.size() + 1, 0);
            auto edge_id = [&edge_ids](const Edge &e) {
                return edge_ids.at(e);
            };
            parities = std::make_unique<FlatParityForest<Graph, WeightMap>>(trees, edge_id, edge_ids.size());
            // the two ends and the edge of every candidate, in arrays, so that the scan does not follow pointers
            candidate_u.reserve(cycles.size());
            candidate_v.reserve(cycles.size());
            candidate_edge.reserve(cycles.size());
            for (const auto &c : cycles) {
                const SPTree<Graph, WeightMap> &tree = *trees[c.tree()];
                candidate_u.push_back(tree.node(boost::source(c.edge(), g))->flat_index());
                candidate_v.push_back(tree.node(boost::target(c.edge(), g))->flat_index());
                candidate_edge.push_back(static_cast<std::uint32_t>(edge_id(c.edge())));
            }
            signed_ids.reserve(16);
            this->edge_ids_for_flags = std::move(edge_ids);
        }

        /**
         * The sizes of the parallel scan of the sorted candidates (with TBB): the number of the first candidates which
         * are scanned by one thread, the size of the next part, which doubles for every part after it, and the
         * smallest number of candidates of a task. They only change the speed, not the result.
         */
        void set_scan_sizes(std::size_t first_part, std::size_t part, std::size_t grain) {
            scan_first_part = first_part;
            scan_part = (std::max)(part, static_cast<std::size_t>(1));
            scan_grain = (std::max)(grain, static_cast<std::size_t>(1));
        }

        std::tuple<std::set<Edge>, WeightType, bool> operator()(const std::set<Edge> &edges) {
            // flags of the signed edges
            for (std::size_t id : signed_ids)
                signed_flags[id] = 0;
            signed_ids.clear();
            for (const Edge &e : edges) {
                const std::size_t id = edge_ids_for_flags.at(e);
                signed_flags[id] = 1;
                signed_ids.push_back(id);
            }
            return compute_shortest_odd_cycle();
        }

    private:

        /* the candidate has an odd intersection with the support vector, from the arrays of the parities and flags */
        bool is_odd(std::size_t i) const {
            return parities->parity(candidate_u[i]) ^ parities->parity(candidate_v[i]) ^ (signed_flags[candidate_edge[i]] != 0);
        }

        template<bool is_tbb_enabled = ParallelUsingTBB>
        std::tuple<std::set<Edge>, WeightType, bool> compute_shortest_odd_cycle(
                typename std::enable_if<!is_tbb_enabled>::type* = 0) {

            PARMCB_PHASE(phase_parity, PHASE_PARITY_UPDATE);
            parities->update(signed_flags);
            PARMCB_PHASE_END(phase_parity);

            std::tuple<std::set<Edge>, WeightType, bool> min;

            PARMCB_PHASE(phase_scan, PHASE_CANDIDATE_SCAN);
            PARMCB_LOCAL_COUNTERS(counters);
            for (std::size_t i = 0; i < cycles.size(); i++) {
                PARMCB_LOCAL_COUNT(counters, COUNTER_CANDIDATES_SCANNED, 1);
                if (!is_odd(i)) {
                    continue;
                }
                std::tuple<std::set<Edge>, WeightType, bool> cc = candidate_cycle_builder.build_odd(trees, cycles[i],
                        std::get<2>(min), std::get<1>(min));

                if (std::get<2>(cc)) {
                    if (sorted_cycles) {
                        return cc;
                    }

                    if (!std::get<2>(min)) {
                        min = cc;
                    } else {
                        if (std::get<1>(cc) < std::get<1>(min)) {
                            min = cc;
                        }
                    }
                }
            }
            return min;
        }

        template<bool is_tbb_enabled = ParallelUsingTBB>
        std::tuple<std::set<Edge>, WeightType, bool> compute_shortest_odd_cycle(
                typename std::enable_if<is_tbb_enabled>::type* = 0) {

            PARMCB_PHASE(phase_parity, PHASE_PARITY_UPDATE);
            tbb::parallel_for(tbb::blocked_range<std::size_t>(0, trees.size()),
                    [&](const tbb::blocked_range<std::size_t> &r) {
                        parities->update(signed_flags, r.begin(), r.end());
                    });
            PARMCB_PHASE_END(phase_parity);
            PARMCB_PHASE(phase_scan, PHASE_CANDIDATE_SCAN);

            if (sorted_cycles) {
                return first_odd_cycle_parallel();
            }

            std::less<WeightType> compare = std::less<WeightType>();
            typedef std::tuple<std::set<Edge>, WeightType, bool> cycle_t;
            auto cycle_min = [compare](const cycle_t &c1, const cycle_t &c2) {
                if (!std::get<2>(c1) || !std::get<2>(c2)) {
                    if (std::get<2>(c1)) {
                        return c1;
                    } else {
                        return c2;
                    }
                }
                // both valid, compare
                if (!compare(std::get<1>(c2), std::get<1>(c1))) {
                    return c1;
                }
                return c2;
            };

            return tbb::parallel_reduce(tbb::blocked_range<std::size_t>(0, cycles.size()),
                    std::make_tuple(std::set<Edge>(), (std::numeric_limits<WeightType>::max)(), false),
                    [&](tbb::blocked_range<std::size_t> r, auto running_min) {
                        PARMCB_LOCAL_COUNTERS(counters);
                        PARMCB_LOCAL_COUNT(counters, COUNTER_CANDIDATES_SCANNED, r.end() - r.begin());
                        for (std::size_t i = r.begin(); i < r.end(); i++) {
                            if (!is_odd(i)) {
                                continue;
                            }
                            auto cc = candidate_cycle_builder.build_odd(trees, cycles[i], std::get<2>(running_min),
                                    std::get<1>(running_min));
                            if (std::get<2>(cc)) {
                                if (!std::get<2>(running_min) || compare(std::get<1>(cc), std::get<1>(running_min))) {
                                    running_min = cc;
                                }
                            }
                        }
                        return running_min;
                    },
                    cycle_min);
        }

        /*
         * With the candidates sorted by weight, the shortest odd cycle is the one of the first candidate which has
         * an odd intersection and gives a cycle, which is what the sequential scan returns. Most of the time it is
         * among the first candidates, so they are scanned by one thread, without the cost of starting the tasks, and
         * the rest in parts which double their size, in parallel. A task stops as soon as a candidate with a smaller
         * position has given a cycle, so the work after it is not done.
         */
        std::tuple<std::set<Edge>, WeightType, bool> first_odd_cycle_parallel() {
            typedef std::tuple<std::set<Edge>, WeightType, bool> cycle_t;
            const std::size_t count = cycles.size();
            const std::size_t first_part = (std::min)(count, scan_first_part);
            {
                PARMCB_LOCAL_COUNTERS(counters);
                for (std::size_t i = 0; i < first_part; i++) {
                    PARMCB_LOCAL_COUNT(counters, COUNTER_CANDIDATES_SCANNED, 1);
                    if (!is_odd(i)) {
                        continue;
                    }
                    cycle_t cc = candidate_cycle_builder.build_odd(trees, cycles[i], false, WeightType());
                    if (std::get<2>(cc)) {
                        return cc;
                    }
                }
            }

            std::atomic<std::size_t> best(count);
            std::mutex best_mutex;
            cycle_t best_cycle(std::set<Edge>(), WeightType(), false);
            std::size_t begin = first_part;
            std::size_t part = scan_part;
            while (begin < count && best.load() == count) {
                part *= 2;
                const std::size_t end = (std::min)(count, begin + part);
                tbb::parallel_for(tbb::blocked_range<std::size_t>(begin, end, scan_grain),
                        [&](const tbb::blocked_range<std::size_t> &r) {
                            PARMCB_LOCAL_COUNTERS(counters);
                            for (std::size_t i = r.begin(); i < r.end(); i++) {
                                if (i >= best.load(std::memory_order_relaxed)) {
                                    break;
                                }
                                PARMCB_LOCAL_COUNT(counters, COUNTER_CANDIDATES_SCANNED, 1);
                                if (!is_odd(i)) {
                                    continue;
                                }
                                cycle_t cc = candidate_cycle_builder.build_odd(trees, cycles[i], false, WeightType());
                                if (std::get<2>(cc)) {
                                    std::lock_guard<std::mutex> lock(best_mutex);
                                    if (i < best.load()) {
                                        best.store(i);
                                        best_cycle = std::move(cc);
                                    }
                                    break;
                                }
                            }
                        });
                begin = end;
            }
            return best_cycle;
        }

        const Graph &g;
        const WeightMap &weight_map;
        const CandidateCycleBuilder<Graph, WeightMap> candidate_cycle_builder;
        std::vector<std::shared_ptr<parmcb::SPTree<Graph, WeightMap>>> &trees;
        std::vector<parmcb::CandidateCycle<Graph, WeightMap>> &cycles;
        bool sorted_cycles;
        // the ids of the edges, the flags of the signed edges by id, and the ids which are flagged
        std::map<Edge, std::size_t> edge_ids_for_flags;
        std::vector<std::uint8_t> signed_flags;
        std::vector<std::size_t> signed_ids;
        // the parities of the nodes of the trees, and the nodes and the edge of every candidate
        std::unique_ptr<FlatParityForest<Graph, WeightMap>> parities;
        std::vector<std::uint32_t> candidate_u;
        std::vector<std::uint32_t> candidate_v;
        std::vector<std::uint32_t> candidate_edge;
        std::size_t scan_first_part = 4096;
        std::size_t scan_part = 4096;
        std::size_t scan_grain = 256;
    };

} // parmcb

#endif
