"""Use the same kernels without JIT on installations without Numba."""
from types import SimpleNamespace

try:
    from numba import config, get_num_threads, njit, prange, set_num_threads
    from numba.typed import List as TypedList
    NUMBA_AVAILABLE = True
except ModuleNotFoundError as error:
    if error.name != 'numba':
        raise
    config = SimpleNamespace(NUMBA_NUM_THREADS=1)
    NUMBA_AVAILABLE = False
    TypedList = list
    prange = range

    def njit(**_):
        return lambda function: function

    def get_num_threads():
        return 1

    def set_num_threads(count):
        if count != 1:
            raise ValueError('Без Numba доступен один поток.')
