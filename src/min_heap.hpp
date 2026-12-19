#ifndef MIN_HEAP_HPP
#define MIN_HEAP_HPP

#include <utility>

#include "common.hpp"

template <typename ValueType, typename KeyType, typename IdxType = vid_t>
class MinHeap
{
private:
    static constexpr IdxType kInvalidIdx = std::numeric_limits<IdxType>::max();

    IdxType n = 0;
    std::vector<std::pair<ValueType, KeyType>> heap;
    std::vector<IdxType> key2idx;

    IdxType shift_up(IdxType cur)
    {
        while (cur > 0) {
            IdxType p = (cur - 1) / 2;
            if (heap[cur].first < heap[p].first) {
                std::swap(heap[cur], heap[p]);
                key2idx[heap[cur].second] = cur;
                key2idx[heap[p].second] = p;
                cur = p;
            } else {
                break;
            }
        }
        return cur;
    }

    void shift_down(IdxType cur)
    {
        while (true) {
            IdxType l = cur * 2 + 1;
            if (l >= n) {
                break;
            }
            IdxType r = l + 1;
            IdxType m = cur;
            if (heap[l].first < heap[m].first) {
                m = l;
            }
            if (r < n && heap[r].first < heap[m].first) {
                m = r;
            }
            if (m != cur) {
                std::swap(heap[cur], heap[m]);
                key2idx[heap[cur].second] = cur;
                key2idx[heap[m].second] = m;
                cur = m;
            } else {
                break;
            }
        }
    }

public:
    MinHeap() = default;

    const std::pair<ValueType, KeyType> *data() const { return heap.data(); }
    IdxType size() const { return n; }

    void insert(ValueType value, KeyType key)
    {
        heap[n] = std::make_pair(value, key);
        key2idx[key] = n++;
        IdxType cur = shift_up(n - 1);
        shift_down(cur);
    }

    bool contains(KeyType key) const
    {
        IdxType idx = key2idx[key];
        return idx < n && heap[idx].second == key;
    }

    /// Decreases key if present in the heap; returns false if absent.
    bool decrease_key(KeyType key, ValueType d = 1)
    {
        if (d == 0) {
            return true;
        }
        IdxType cur = key2idx[key];
        if (cur >= n || heap[cur].second != key) {
            return false;
        }
        CHECK_GE(heap[cur].first, d) << "value cannot be negative at key " << key;
        if (heap[cur].first == 0) {
            return true;
        }
        heap[cur].first -= d;
        shift_up(cur);
        return true;
    }

    /// Inserts (old_value, key) if absent, then decreases key by d (used by HEP).
    void decrease_or_insert(KeyType key, ValueType d, ValueType old_value)
    {
        if (!contains(key)) {
            insert(old_value, key);
        }
        IdxType cur = key2idx[key];
        CHECK(cur < n && heap[cur].second == key) << "key not found " << key;
        CHECK_GE(heap[cur].first, d) << "value cannot be negative at key " << key;
        heap[cur].first -= d;
        shift_up(cur);
    }

    bool remove(KeyType key)
    {
        IdxType cur = key2idx[key];
        if (cur >= n || heap[cur].second != key) {
            return false;
        }
        key2idx[key] = kInvalidIdx;
        --n;
        if (cur < n) {
            heap[cur] = heap[n];
            key2idx[heap[cur].second] = cur;
            cur = shift_up(cur);
            shift_down(cur);
        }
        return true;
    }

    bool get_min(ValueType &value, KeyType &key) const
    {
        if (n > 0) {
            value = heap[0].first;
            key = heap[0].second;
            return true;
        }
        return false;
    }

    void reserve(IdxType nelements)
    {
        n = 0;
        heap.resize(nelements);
        key2idx.assign(nelements, kInvalidIdx);
    }

    void clear()
    {
        n = 0;
    }

    void clear_all()
    {
        n = 0;
        heap.clear();
        key2idx.clear();
        heap.shrink_to_fit();
        key2idx.shrink_to_fit();
    }
};

#endif
