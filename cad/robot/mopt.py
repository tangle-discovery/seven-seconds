"""meshoptimizer's Python wrapper leaves C argument types unset, which corrupts size_t arguments passed on
the stack (it crashed here). Two calls with the types spelled out."""
import ctypes as C
import numpy as np
import meshoptimizer.simplifier as _s
L = _s.lib; U, F, Z, B = C.POINTER(C.c_uint), C.POINTER(C.c_float), C.c_size_t, C.POINTER(C.c_ubyte); ABSOLUTE = 4
L.meshopt_simplify.argtypes = [U, U, Z, F, Z, Z, Z, C.c_float, C.c_uint, F]; L.meshopt_simplify.restype = Z
L.meshopt_simplifyWithAttributes.argtypes = [U, U, Z, F, Z, Z, F, Z, F, Z, B, Z, C.c_float, C.c_uint, F]; L.meshopt_simplifyWithAttributes.restype = Z
p = lambda a, t: a.ctypes.data_as(t)


def simplify(V, F_, tris, err_mm):
    V = np.ascontiguousarray(V, np.float32); I = np.ascontiguousarray(F_, np.uint32).ravel(); O = np.zeros(len(I), np.uint32); e = C.c_float()
    n = L.meshopt_simplify(p(O, U), p(I, U), len(I), p(V, F), len(V), 12, tris * 3, err_mm, ABSOLUTE, C.byref(e)); return O[:n].reshape(-1, 3).astype(np.int64), e.value


def simplify_attr(V, A, w, F_, tris, err_mm):
    V = np.ascontiguousarray(V, np.float32); A = np.ascontiguousarray(A, np.float32); w = np.ascontiguousarray(w, np.float32); I = np.ascontiguousarray(F_, np.uint32).ravel(); O = np.zeros(len(I), np.uint32); e = C.c_float()
    n = L.meshopt_simplifyWithAttributes(p(O, U), p(I, U), len(I), p(V, F), len(V), 12, p(A, F), A.strides[0], p(w, F), A.shape[1], None, tris * 3, err_mm, ABSOLUTE, C.byref(e)); return O[:n].reshape(-1, 3).astype(np.int64), e.value
