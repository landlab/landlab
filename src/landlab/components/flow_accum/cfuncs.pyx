cimport cython

# https://cython.readthedocs.io/en/stable/src/userguide/fusedtypes.html
ctypedef fused id_t:
    cython.integral
    long long


@cython.boundscheck(False)
@cython.wraparound(False)
cdef Py_ssize_t _add_to_stack(
    Py_ssize_t node,
    Py_ssize_t index,
    id_t [::1] order,
    const id_t [::1] offsets,
    const id_t [::1] donors,
) noexcept nogil:
    """Write node and its upstream subtree into order starting at index.

    Visit donors in their stored order, skipping the node itself.
    Return the next unused index in order.
    """
    cdef Py_ssize_t i
    cdef Py_ssize_t donor

    order[index] = node
    index += 1

    for i in range(offsets[node], offsets[node + 1]):
        donor = donors[i]
        if donor != node:
            index = _add_to_stack(
                donor, index, order, offsets, donors
            )

    return index


@cython.boundscheck(False)
@cython.wraparound(False)
def _make_ordered_node_array(
    const id_t [::1] receivers,
    const id_t [::1] offsets,
    const id_t [::1] donors,
    id_t [::1] order,
):
    """Fill order with node IDs from downstream to upstream.

    Visit self-receiving nodes in ascending ID order and traverse each
    basin depth first. Raise ValueError if a cycle leaves nodes unvisited.
    """
    cdef Py_ssize_t node
    cdef Py_ssize_t index = 0
    cdef Py_ssize_t n_nodes = len(receivers)

    with nogil:
        for node in range(n_nodes):
            if receivers[node] == node:
                index = _add_to_stack(
                    node, index, order, offsets, donors
                )

    if index != n_nodes:
        raise ValueError("receivers contain a closed loop")


@cython.boundscheck(False)
cpdef _accumulate_to_n(
    long size,
    long q,
    id_t [:] s,
    id_t [:, :] r,
    cython.floating [:, :] p,
    cython.floating [:] drainage_area,
    cython.floating [:] discharge,
):
    """
    Accumulates drainage area and discharge, permitting transmission losses.
    """
    cdef int donor, recvr, i, v
    cdef float accum, proportion

    # Iterate backward through the list, which means we work from upstream to
    # downstream.
    for i in range(size - 1, -1, -1):
        donor = s[i]
        for v in range(q):
            recvr = r[donor, v]
            proportion = p[donor, v]
            if proportion > 0.:
                if donor != recvr:
                    drainage_area[recvr] += proportion*drainage_area[donor]
                    accum = discharge[recvr] + proportion*discharge[donor]
                    if accum < 0.:
                        accum = 0.
                    discharge[recvr] = accum


@cython.boundscheck(False)
@cython.wraparound(False)
@cython.nonecheck(False)
def _accumulate_bw(
    const Py_ssize_t size,
    const id_t [:] donors,
    const id_t [:] receivers,
    cython.floating [::1] drainage_area,
    cython.floating [::1] discharge,
):
    """
    Accumulates drainage area and discharge, permitting transmission losses.
    """
    cdef Py_ssize_t donor
    cdef Py_ssize_t recvr
    cdef Py_ssize_t i
    cdef double accum

    # Iterate backward through the list, which means we work from upstream to
    # downstream.
    with nogil:
        for i in range(size - 1, -1, -1):
            donor = donors[i]
            recvr = receivers[donor]
            if donor != recvr:
                drainage_area[recvr] += drainage_area[donor]
                accum = discharge[recvr] + discharge[donor]
                if accum < 0.:
                    accum = 0.
                discharge[recvr] = accum


@cython.boundscheck(False)
cpdef _make_donors(
    long size,
    id_t [:] w,
    id_t [:] D,
    const id_t [:] delta,
    const id_t [:] r,
):
    """Determines number of donors"""
    cdef int ri, i
    for i in range(size):
        ri = r[i]
        D[delta[ri] + w[ri]] = i
        w[ri] += 1


@cython.boundscheck(False)
cpdef _make_donors_to_n(
    long size,
    long q,
    id_t [:] w,
    id_t [:] D,
    id_t [:] delta,
    id_t [:, :] r,
    cython.floating [:, :] p,
):
    """Determines number of donors for route to n"""
    cdef int ri, i, v, ind
    for v in range(q):
        for i in range(size):
            ri = r[i, v]
            if p[i, v] > 0:
                ind = delta[ri] + w[ri]
                D[ind] = i
                w[ri] += 1
