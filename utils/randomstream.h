#ifndef IQTREE_RANDOMSTREAM_H
#define IQTREE_RANDOMSTREAM_H

// Use the current partition's stream when a partition search is active.
int *getRandomStream();

class ScopedRandomStream {
public:
    explicit ScopedRandomStream(int seed);
    ~ScopedRandomStream();
    ScopedRandomStream(const ScopedRandomStream &) = delete;
    ScopedRandomStream &operator=(const ScopedRandomStream &) = delete;

private:
    int *previous;
    int *stream = nullptr;
};

#endif
