#ifndef DENSE_BITSET_HPP
#define DENSE_BITSET_HPP

#include <cstdlib>
#include <iterator>
#include <utility>

#include "common.hpp"

class dense_bitset
{
private:
    using word_t = uint64_t;
    static constexpr size_t kWordBits = 64;

    static inline size_t popcount_word(word_t w)
    {
        return static_cast<size_t>(__builtin_popcountll(w));
    }

    static inline size_t ctz_word(word_t w)
    {
        return static_cast<size_t>(__builtin_ctzll(w));
    }

    static inline void bit_to_pos(size_t b, size_t &arrpos, size_t &bitpos)
    {
        arrpos = b / kWordBits;
        bitpos = b & (kWordBits - 1);
    }

    // Returns 0 on failure
    inline size_t next_bit_in_block(size_t b, word_t block) const
    {
        const word_t below_selected_bit =
            ~word_t(0) - (((word_t(1) << b) - 1) | (word_t(1) << b));
        const word_t x = block & below_selected_bit;
        return x == 0 ? 0 : ctz_word(x);
    }

    // Returns 0 on failure
    inline size_t first_bit_in_block(word_t block) const
    {
        return block == 0 ? 0 : ctz_word(block);
    }

    void fix_trailing_bits()
    {
        if (arrlen == 0) {
            return;
        }
        const size_t lastbits = len % kWordBits;
        if (lastbits == 0) {
            return;
        }
        array[arrlen - 1] &= ((word_t(1) << lastbits) - 1);
    }

    word_t *array;
    size_t len;
    size_t arrlen;

public:
    /// Constructs a bitset of 0 length
    dense_bitset() : array(nullptr), len(0), arrlen(0) {}

    /// Constructs a bitset with 'size' bits. All bits will be cleared.
    explicit dense_bitset(size_t size) : array(nullptr), len(0), arrlen(0)
    {
        resize(size);
        clear();
    }

    /// Copy constructor
    dense_bitset(const dense_bitset &db) : array(nullptr), len(0), arrlen(0)
    {
        *this = db;
    }

    /// Move constructor
    dense_bitset(dense_bitset &&other) noexcept
        : array(std::exchange(other.array, nullptr)),
          len(std::exchange(other.len, 0)),
          arrlen(std::exchange(other.arrlen, 0))
    {
    }

    /// Destructor
    ~dense_bitset() { std::free(array); }

    /// Copy assignment
    inline dense_bitset &operator=(const dense_bitset &db)
    {
        if (this == &db) {
            return *this;
        }
        resize(db.size());
        if (arrlen > 0) {
            std::memcpy(array, db.array, sizeof(word_t) * arrlen);
        }
        return *this;
    }

    /// Move assignment
    inline dense_bitset &operator=(dense_bitset &&other) noexcept
    {
        if (this != &other) {
            std::free(array);
            array = std::exchange(other.array, nullptr);
            len = std::exchange(other.len, 0);
            arrlen = std::exchange(other.arrlen, 0);
        }
        return *this;
    }

    friend void swap(dense_bitset &a, dense_bitset &b) noexcept
    {
        using std::swap;
        swap(a.array, b.array);
        swap(a.len, b.len);
        swap(a.arrlen, b.arrlen);
    }

    /** Resizes the current bitset to hold n bits.
     *  Existing bits in [0, min(old_n, n)) are preserved; new bits are zeroed.
     */
    inline void resize(size_t n)
    {
        len = n;
        const size_t prev_arrlen = arrlen;
        arrlen = (n + kWordBits - 1) / kWordBits;
        if (arrlen == 0) {
            std::free(array);
            array = nullptr;
            return;
        }
        word_t *new_array =
            static_cast<word_t *>(std::realloc(array, sizeof(word_t) * arrlen));
        CHECK(new_array != nullptr) << "dense_bitset allocation failed";
        array = new_array;
        if (arrlen > prev_arrlen) {
            std::memset(array + prev_arrlen, 0, sizeof(word_t) * (arrlen - prev_arrlen));
        }
        fix_trailing_bits();
    }

    /// Sets all bits to 0
    inline void clear()
    {
        if (arrlen > 0) {
            std::memset(array, 0, sizeof(word_t) * arrlen);
        }
    }

    inline bool empty() const
    {
        for (size_t i = 0; i < arrlen; ++i) {
            if (array[i]) {
                return false;
            }
        }
        return true;
    }

    /// Sets all bits to 1
    inline void fill()
    {
        for (size_t i = 0; i < arrlen; ++i) {
            array[i] = ~word_t(0);
        }
        fix_trailing_bits();
    }

    /// Prefetches the word containing the bit b
    inline void prefetch(size_t b) const
    {
        __builtin_prefetch(&(array[b / kWordBits]));
    }

    /// Returns the value of the bit b
    inline bool get(size_t b) const
    {
        size_t arrpos, bitpos;
        bit_to_pos(b, arrpos, bitpos);
        return (array[arrpos] & (word_t(1) << bitpos)) != 0;
    }

    /// Atomically sets the bit at position b to true returning the old value
    inline bool set_bit(size_t b)
    {
        size_t arrpos, bitpos;
        bit_to_pos(b, arrpos, bitpos);
        const word_t mask = word_t(1) << bitpos;
        return (__sync_fetch_and_or(array + arrpos, mask) & mask) != 0;
    }

    /// Atomically xors a bit with 1
    inline bool xor_bit(size_t b)
    {
        size_t arrpos, bitpos;
        bit_to_pos(b, arrpos, bitpos);
        const word_t mask = word_t(1) << bitpos;
        return (__sync_fetch_and_xor(array + arrpos, mask) & mask) != 0;
    }

    /// Returns the value of the word containing the bit b
    inline word_t containing_word(size_t b) const
    {
        size_t arrpos, bitpos;
        bit_to_pos(b, arrpos, bitpos);
        return array[arrpos];
    }

    /// Atomically returns the value of the word containing bit b and zeroes it
    inline word_t get_containing_word_and_zero(size_t b)
    {
        size_t arrpos, bitpos;
        bit_to_pos(b, arrpos, bitpos);
        return __sync_lock_test_and_set(&array[arrpos], word_t(0));
    }

    inline void transfer_approximate_unsafe(dense_bitset &other, size_t &start, size_t &b)
    {
        CHECK_EQ(other.len, len);
        CHECK_EQ(other.arrlen, arrlen);
        if (arrlen == 0) {
            b = 0;
            return;
        }
        size_t arrpos, bitpos;
        bit_to_pos(start, arrpos, bitpos);
        if (arrpos >= arrlen) {
            arrpos = 0;
        }
        const size_t initial_arrpos = arrpos;
        size_t transferred = 0;
        while (transferred < b) {
            if (other.array[arrpos] > 0) {
                transferred += popcount_word(other.array[arrpos]);
                array[arrpos] |= other.array[arrpos];
                other.array[arrpos] = 0;
            }
            ++arrpos;
            if (arrpos >= other.arrlen) {
                arrpos = 0;
            }
            if (arrpos == initial_arrpos) {
                break;
            }
        }
        start = kWordBits * arrpos;
        b = transferred;
    }

    /// Non-atomic fast set_bit returning the old value
    inline bool set_bit_unsync(size_t b)
    {
        size_t arrpos, bitpos;
        bit_to_pos(b, arrpos, bitpos);
        const word_t mask = word_t(1) << bitpos;
        const bool ret = (array[arrpos] & mask) != 0;
        array[arrpos] |= mask;
        return ret;
    }

    /// Atomically sets bit b to value returning the old value
    inline bool set(size_t b, bool value)
    {
        return value ? set_bit(b) : clear_bit(b);
    }

    /// Non-atomic set bit b to value returning the old value
    inline bool set_unsync(size_t b, bool value)
    {
        return value ? set_bit_unsync(b) : clear_bit_unsync(b);
    }

    /// Atomically clears bit b returning the old value
    inline bool clear_bit(size_t b)
    {
        size_t arrpos, bitpos;
        bit_to_pos(b, arrpos, bitpos);
        const word_t test_mask = word_t(1) << bitpos;
        const word_t clear_mask = ~test_mask;
        return (__sync_fetch_and_and(array + arrpos, clear_mask) & test_mask) != 0;
    }

    /// Non-atomic clear_bit returning the old value
    inline bool clear_bit_unsync(size_t b)
    {
        size_t arrpos, bitpos;
        bit_to_pos(b, arrpos, bitpos);
        const word_t test_mask = word_t(1) << bitpos;
        const bool ret = (array[arrpos] & test_mask) != 0;
        array[arrpos] &= ~test_mask;
        return ret;
    }

    struct bit_pos_iterator {
        using iterator_category = std::input_iterator_tag;
        using value_type = size_t;
        using difference_type = ptrdiff_t;
        using reference = const size_t;
        using pointer = const size_t *;

        size_t pos;
        const dense_bitset *db;

        bit_pos_iterator() : pos(static_cast<size_t>(-1)), db(nullptr) {}
        bit_pos_iterator(const dense_bitset *db, size_t pos) : pos(pos), db(db) {}

        size_t operator*() const { return pos; }
        size_t operator++()
        {
            if (!db->next_bit(pos)) {
                pos = static_cast<size_t>(-1);
            }
            return pos;
        }
        size_t operator++(int)
        {
            size_t prevpos = pos;
            if (!db->next_bit(pos)) {
                pos = static_cast<size_t>(-1);
            }
            return prevpos;
        }
        bool operator==(const bit_pos_iterator &other) const
        {
            CHECK_EQ(db, other.db);
            return other.pos == pos;
        }
        bool operator!=(const bit_pos_iterator &other) const
        {
            CHECK_EQ(db, other.db);
            return other.pos != pos;
        }
    };

    using iterator = bit_pos_iterator;
    using const_iterator = bit_pos_iterator;

    bit_pos_iterator begin() const
    {
        size_t pos;
        if (!first_bit(pos)) {
            pos = static_cast<size_t>(-1);
        }
        return bit_pos_iterator(this, pos);
    }

    bit_pos_iterator end() const
    {
        return bit_pos_iterator(this, static_cast<size_t>(-1));
    }

    inline bool first_bit(size_t &b) const
    {
        for (size_t i = 0; i < arrlen; ++i) {
            if (array[i]) {
                b = i * kWordBits + first_bit_in_block(array[i]);
                return true;
            }
        }
        return false;
    }

    inline bool first_zero_bit(size_t &b) const
    {
        for (size_t i = 0; i < arrlen; ++i) {
            if (~array[i]) {
                size_t candidate = i * kWordBits + first_bit_in_block(~array[i]);
                if (candidate < len) {
                    b = candidate;
                    return true;
                }
                return false;
            }
        }
        return false;
    }

    inline bool next_bit(size_t &b) const
    {
        size_t arrpos, bitpos;
        bit_to_pos(b, arrpos, bitpos);
        bitpos = next_bit_in_block(bitpos, array[arrpos]);
        if (bitpos != 0) {
            b = arrpos * kWordBits + bitpos;
            return true;
        }
        for (size_t i = arrpos + 1; i < arrlen; ++i) {
            if (array[i]) {
                b = i * kWordBits + first_bit_in_block(array[i]);
                return true;
            }
        }
        return false;
    }

    inline size_t size() const { return len; }

    size_t popcount() const
    {
        size_t ret = 0;
        for (size_t i = 0; i < arrlen; ++i) {
            ret += popcount_word(array[i]);
        }
        return ret;
    }

    /// Computes popcount(*this | other) without allocating a temporary bitset.
    size_t union_popcount(const dense_bitset &other) const
    {
        CHECK_EQ(len, other.len);
        size_t ret = 0;
        for (size_t i = 0; i < arrlen; ++i) {
            ret += popcount_word(array[i] | other.array[i]);
        }
        return ret;
    }

    /// Performs (*this |= other) in-place, reporting whether they intersected
    /// and returning the resulting popcount.
    size_t union_with(const dense_bitset &other, bool &has_intersection)
    {
        CHECK_EQ(len, other.len);
        has_intersection = false;
        size_t ret = 0;
        for (size_t i = 0; i < arrlen; ++i) {
            if ((array[i] & other.array[i]) != 0) {
                has_intersection = true;
            }
            array[i] |= other.array[i];
            ret += popcount_word(array[i]);
        }
        return ret;
    }

    bool operator==(const dense_bitset &other) const
    {
        if (len != other.len) {
            return false;
        }
        if (arrlen == 0) {
            return true;
        }
        return std::memcmp(array, other.array, sizeof(word_t) * arrlen) == 0;
    }

    bool operator!=(const dense_bitset &other) const
    {
        return !(*this == other);
    }

    dense_bitset operator&(const dense_bitset &other) const
    {
        CHECK_EQ(size(), other.size());
        dense_bitset ret(size());
        for (size_t i = 0; i < arrlen; ++i) {
            ret.array[i] = array[i] & other.array[i];
        }
        return ret;
    }

    dense_bitset operator|(const dense_bitset &other) const
    {
        CHECK_EQ(size(), other.size());
        dense_bitset ret(size());
        for (size_t i = 0; i < arrlen; ++i) {
            ret.array[i] = array[i] | other.array[i];
        }
        return ret;
    }

    dense_bitset operator-(const dense_bitset &other) const
    {
        CHECK_EQ(size(), other.size());
        dense_bitset ret(size());
        for (size_t i = 0; i < arrlen; ++i) {
            ret.array[i] = array[i] & ~other.array[i];
        }
        return ret;
    }

    dense_bitset &operator&=(const dense_bitset &other)
    {
        CHECK_EQ(size(), other.size());
        for (size_t i = 0; i < arrlen; ++i) {
            array[i] &= other.array[i];
        }
        return *this;
    }

    dense_bitset &operator|=(const dense_bitset &other)
    {
        CHECK_EQ(size(), other.size());
        for (size_t i = 0; i < arrlen; ++i) {
            array[i] |= other.array[i];
        }
        return *this;
    }

    dense_bitset &operator-=(const dense_bitset &other)
    {
        CHECK_EQ(size(), other.size());
        for (size_t i = 0; i < arrlen; ++i) {
            array[i] &= ~other.array[i];
        }
        return *this;
    }

    void invert()
    {
        for (size_t i = 0; i < arrlen; ++i) {
            array[i] = ~array[i];
        }
        fix_trailing_bits();
    }
};

#endif
