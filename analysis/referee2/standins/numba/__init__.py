def njit(*a, **k):
    if a and callable(a[0]):
        return a[0]
    return lambda f: f
