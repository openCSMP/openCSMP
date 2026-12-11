// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef FIBONACCI_HEAP_H
#define FIBONACCI_HEAP_H

/**
@file FibonacciHeap.h
@brief Fibonacci heap: a priority queue with amortised O(1) insertion and decrease-key and O(log n) extraction of the minimum.

@author Andrew J. Bromage
@date 2015-2017
*/

#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>

namespace csmp {

namespace detail {

    /**
        Node of a FibonacciHeap: a key (the priority) with a value, the links to its siblings (circular,
        doubly-linked list), to one of its children and to its parent.

        Client code obtains a pointer to the node of an element from FibonacciHeap::insert() or
        FibonacciHeap::minimum() (a 'finger') and may read the key and the value. The key of a node that is in
        a heap must only be changed with FibonacciHeap::decrease_key(); the other members are managed by the heap.
    */
    template<typename K, typename V>
    struct FibonacciHeap_Node
    {
        FibonacciHeap_Node(const FibonacciHeap_Node&) = delete;
        FibonacciHeap_Node(FibonacciHeap_Node&&) = delete;
        FibonacciHeap_Node& operator=(const FibonacciHeap_Node&) = delete;

        K key_;            ///< priority; the heap is ordered by increasing key
        V value_;          ///< payload
        uint64_t degree_;  ///< number of children
        bool mark_;        ///< has this node lost a child since it became the child of its parent?

        FibonacciHeap_Node* prev_;    ///< previous sibling (the node itself if it has none)
        FibonacciHeap_Node* next_;    ///< next sibling (the node itself if it has none)
        FibonacciHeap_Node* child_;   ///< one of the children, nullptr if there are none
        FibonacciHeap_Node* parent_;  ///< nullptr for a root

        FibonacciHeap_Node(K key, V value)
            : key_(std::move(key)),
              value_(std::move(value)),
              degree_(0),
              mark_(false),
              prev_(this),
              next_(this),
              child_(nullptr),
              parent_(nullptr)
        {
        }

        /// is this node the only one in its list of siblings?
        bool singleton() const noexcept {
            return next_ == this;
        }

        /// joins the sibling list of n with the sibling list of this node
        void link(FibonacciHeap_Node* n)  noexcept {
            next_->prev_ = n->prev_;
            n->prev_->next_ = next_;
            next_ = n;
            n->prev_ = this;
        }

        /// takes this node out of its list of siblings
        void unlink() noexcept {
            prev_->next_ = next_;
            next_->prev_ = prev_;
            next_ = prev_ = this;
        }

        /// makes n, which must not have siblings, a child of this node
        void add_child(FibonacciHeap_Node* n) noexcept {
            if (!child_) {
                child_ = n;
            }
            else {
                child_->link(n);
            }
            n->parent_ = this;
            n->mark_ = false;
            ++degree_;
        }

        /// removes the child n from this node; n has neither parent nor siblings afterwards
        void remove_child(FibonacciHeap_Node* n) noexcept
        {
            if (n->singleton()) {
                child_ = nullptr;
            }
            else {
                if (child_ == n) {
                    child_ = n->next_;
                }
                n->unlink();
            }
            n->parent_ = nullptr;
            n->mark_ = false;
            --degree_;
        }

        /// the value (payload)
        const V& getV() const noexcept {return value_;}
        /// the key (priority)
        const K& getK() const noexcept {return key_;}
    };
}


/// A Fibonacci min-heap
/**
    Priority queue of (key, value) pairs that gives access to the element with the smallest key.
    K needs the comparison operators <, > and <=; elements with equal keys are returned in unspecified order.

    Costs (n = number of elements; amortised, i.e. averaged over a sequence of operations):
    @verbatim
    insert()            O(1)
    minimum()           O(1)
    decrease_key()      O(1)
    remove_minimum()    O(log n)
    remove()            O(log n)
    clear(), destructor O(n)
    @endverbatim

    insert() returns a 'finger', a pointer to the node of the new element. Keep it if the element is to be
    removed or its key decreased later; this is how the discrete event simulation (DES) transport schemes
    cancel and reschedule the events of finite volumes:
    @code
    csmp::FibonacciHeap<double,size_t>  events;                 // key: time of the event, value: index of the finite volume
    auto finger = events.insert( 12.5, 7 );                    // schedule
    events.insert( 3.0, 2 );
    double next_time = events.minimum()->getK();               // 3.0
    events.remove( finger );                                   // cancel the event of finite volume 7
    finger = events.insert( 9.0, 7 );                          // reschedule it
    events.decrease_key( finger, 1.0 );                        // or bring it forward
    while ( !events.empty() ) {
        size_t finite_volume = events.minimum()->getV();
        events.remove_minimum();
    }
    @endcode

    Fingers and ownership: the heap owns its nodes and deletes them. A finger is valid until its element is
    removed (remove_minimum(), remove(), clear(), destructor); using it afterwards is undefined behaviour.
    The other operations do not invalidate fingers. A key can only be decreased; to increase it, remove the
    element and insert it again.

    The heap can neither be copied nor moved, and it is not thread-safe.

    See:
      Fredman & Tarjan, "Fibonacci heaps and their uses in improved network
      optimization algorithms", JACM 34 (3): 596–615, Jul 1987.

      doi:10.1145/28869.28874
 */
template<typename K, typename V>
class FibonacciHeap
{
    FibonacciHeap(const FibonacciHeap&) = delete;
    FibonacciHeap(FibonacciHeap&&) = delete;
    FibonacciHeap& operator=(const FibonacciHeap&) = delete;

    typedef detail::FibonacciHeap_Node<K,V>* node_ptr;
    typedef const detail::FibonacciHeap_Node<K,V>* const_node_ptr;

    // A tree whose root has k children contains at least F(k+2) >= phi^k nodes (phi = 1.618...), so that the
    // number of children of a node is at most log_phi(n) < 1.4405 log2(n). The table has one entry per possible
    // number of children for any number of elements that a size_t can hold.
    static constexpr size_t consolidation_size_ = 3 * std::numeric_limits<size_t>::digits / 2 + 2;

    node_ptr root_;    // root with the smallest key; the roots form a circular list
    size_t count_;     // number of elements
    node_ptr consolidation_[consolidation_size_];  // scratch space of remove_current_root()


    /// makes the children of the minimum root roots
    void promote_children_of_root() noexcept
    {
        if (!root_->child_) {
            return;
        }

        node_ptr child = root_->child_;
        do {
            child->parent_ = nullptr;
            child = child->next_;
        } while (child != root_->child_);
        root_->child_ = nullptr;
        root_->link(child);
    }


    /// cuts the node from its parent and makes it a root; a parent that loses its second child is cut as well
    void cascading_cut(node_ptr node) noexcept
    {
        node_ptr parent = node->parent_;
        for (;;) {
            parent->remove_child(node);
            insert_node(node);
            if (!parent->parent_) {
                return;
            }
            else if (!parent->mark_) {
                parent->mark_ = true;
                return;
            }
            else {
                node = parent;
                parent = parent->parent_;
            }
        }
    }


    /// deletes the node that root_ points to (not necessarily the minimum, see remove()), joins the remaining
    /// trees so that no two roots have the same number of children, and finds the new minimum
    void remove_current_root()
    {
        if (!root_) {
            return;
        }

        --count_;
        promote_children_of_root();

        if (root_->next_ == root_) {
            node_ptr root = root_;
            root_ = nullptr;
            delete root;
            return;
        }

        // only the part of the table that the remaining count_ elements can reach is used
        size_t used_entries = 3 * static_cast<size_t>( std::bit_width(count_) ) / 2 + 2;
        if (used_entries > consolidation_size_) {
            used_entries = consolidation_size_;
        }
        for (size_t i = 0; i < used_entries; ++i) {
            consolidation_[i] = nullptr;
        }
        node_ptr curr = root_->next_;
        do {
            uint64_t d = curr->degree_;
            node_ptr current = curr;
            curr = curr->next_;
            while (consolidation_[d]) {
                node_ptr other = consolidation_[d];
                if (current->key_ > other->key_) {
                    std::swap(other, current);
                }
                other->unlink();
                current->add_child(other);
                consolidation_[d] = nullptr;
                ++d;
            }
            consolidation_[d] = current;
        } while (curr != root_);

        {
            node_ptr root = root_;
            root_ = nullptr;
            delete root;
        }

        for (size_t i = 0; i < used_entries; ++i) {
            node_ptr newRoot = consolidation_[i];
            if (newRoot) {
                newRoot->next_ = newRoot->prev_ = newRoot;
                insert_node(newRoot);
            }
        }
    }

    /// adds the node (without siblings) to the roots and updates the minimum
    node_ptr insert_node(node_ptr new_node) noexcept
    {
        if (!root_) {
            root_ = new_node;
        }
        else {
            root_->link(new_node);
            if (new_node->key_ < root_->key_)
            {
                root_ = new_node;
            }
        }
        return new_node;
    }


public:
    typedef K key_type;
    typedef V value_type;
    typedef node_ptr finger;              ///< handle of an element, see the class documentation
    typedef const_node_ptr const_finger;

    /// Constructor: an empty heap
    FibonacciHeap()
        : root_(nullptr), count_(0)
    {
    }

    /// Remove all elements from the heap; all fingers become invalid
    void clear()
    {
        // The children of each root are promoted to roots before the root is deleted, until no root is left.
        // (Formerly the children of the last remaining root were not promoted: a heap that was destroyed or
        // cleared while it held trees, i.e. after a remove_minimum() with more than one element left, leaked them.)
        while (root_) {
            promote_children_of_root();
            node_ptr root = root_;
            if (root->next_ == root) {
                root_ = nullptr;
            }
            else {
                root_ = root->next_;
                root->unlink();
            }
            delete root;
        }
        count_ = 0;
    }

    /// Destructor; deletes all elements
    ~FibonacciHeap()
    {
        clear();
    }

    /// Number of elements in the heap
    uint64_t size() const noexcept
    {
        return count_;
    }

    /// Is the heap empty
    bool empty() const noexcept
    {
        return count_ == 0;
    }


    /// Insert an element in the heap; returns its finger
    finger insert(K key, V value)
    {
        node_ptr new_node = new detail::FibonacciHeap_Node<K,V>(std::move(key), std::move(value));
        ++count_;
        return insert_node(new_node);
    }


    /// Insert a node that was created with new and is not part of a heap; the heap takes ownership of it
    /// @pre new_node is not nullptr and has neither parent, children nor siblings
    finger insert(node_ptr new_node)
    {
        ++count_;
        return insert_node(new_node);
    }


    /// The element with the smallest key; nullptr if the heap is empty
    finger minimum() noexcept
    {
        return root_;
    }


    /// The element with the smallest key; nullptr if the heap is empty
    const_finger minimum() const noexcept
    {
        return root_;
    }


    /// Remove the element with the smallest key; does nothing if the heap is empty
    void remove_minimum()
    {
        remove_current_root();
    }


    /// Decrease the key of an element in the heap
    /// @param node finger of an element of this heap
    /// @param new_key must not be greater than the present key of the element
    /// @throw std::invalid_argument if new_key is greater than the present key; the heap is not changed
    void decrease_key(finger node, K new_key)
    {
        if (new_key > node->key_) {
            throw std::invalid_argument("csmp::FibonacciHeap::decrease_key: the new key is greater than the present key");
        }
        node->key_ = std::move(new_key);
        node_ptr parent = node->parent_;
        if (!parent) {
            if (node->key_ < root_->key_) {
                root_ = node;
            }
            return;
        }
        else if (parent->key_ <= node->key_) {
            return;
        }

        cascading_cut(node);
    }


    /// Remove an element from the heap; its finger becomes invalid
    /// @param node finger of an element of this heap; nullptr is ignored
    void remove(node_ptr node)
    {
        if (!node) {
            return;
        }
        if (node->parent_) {
            cascading_cut(node);
        }
        root_ = node;
        remove_current_root();
    }

};

} // csmp


#endif // FIBONACCI_HEAP_H
