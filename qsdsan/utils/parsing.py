#!/usr/bin/env python3
# -*- coding: utf-8 -*-
'''
QSDsan: Quantitative Sustainable Design for sanitation and resource recovery systems

This module is developed by:

    Joy Zhang <joycheung1994@gmail.com>

    Yalin Li <mailto.yalin.li@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/QSDsan/blob/main/LICENSE.txt
for license details.
'''

import ast
import numpy as np
from ..units_of_measure import parse_lca_unit

__all__ = (
    'dct_from_str',
    'get_stoichiometric_coeff',
    'parse_unit',
    )


# %%

def _load_sympy():
    from sympy import symbols, simplify, Matrix, solve
    return symbols, simplify, Matrix, solve


_SAFE_FUNCTIONS = (
    'Abs', 'Max', 'Min', 'Rational',
    'exp', 'log', 'sqrt', 'sign', 'ceiling', 'floor',
    'sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'atan2',
    'sinh', 'cosh', 'tanh', 'asinh', 'acosh', 'atanh',
)


def _parse_expression(expression, local_dict):
    '''Parse a mathematical expression without evaluating arbitrary Python.

    Numeric literals, arithmetic operators, symbolic names, and a fixed set of
    SymPy functions are supported. Bare names not in ``local_dict`` become SymPy
    symbols for backward compatibility. Other Python syntax, including strings,
    attribute access, subscripts, and arbitrary function calls, is rejected.
    '''
    import sympy

    functions = {name: getattr(sympy, name) for name in _SAFE_FUNCTIONS}
    constants = {'E': sympy.E, 'pi': sympy.pi}

    def unsupported(node):
        return ValueError(
            f'{type(node).__name__} is not supported in mathematical expression '
            f'{expression!r}.'
        )

    def evaluate(node):
        if isinstance(node, ast.Expression):
            return evaluate(node.body)
        if isinstance(node, ast.Constant):
            value = node.value
            if type(value) is int: return sympy.Integer(value)
            if type(value) is float: return sympy.Float(value)
            raise unsupported(node)
        if isinstance(node, ast.Name):
            name = node.id
            if name.startswith('_'):
                raise ValueError(
                    f'Name {name!r} is not allowed in mathematical expression '
                    f'{expression!r}.'
                )
            if name in local_dict: return local_dict[name]
            if name in constants: return constants[name]
            return sympy.Symbol(name)
        if isinstance(node, ast.UnaryOp):
            value = evaluate(node.operand)
            if isinstance(node.op, ast.UAdd): return value
            if isinstance(node.op, ast.USub): return -value
            raise unsupported(node.op)
        if isinstance(node, ast.BinOp):
            left = evaluate(node.left)
            right = evaluate(node.right)
            if isinstance(node.op, ast.Add): return left + right
            if isinstance(node.op, ast.Sub): return left - right
            if isinstance(node.op, ast.Mult): return left * right
            if isinstance(node.op, ast.Div): return left / right
            if isinstance(node.op, ast.Pow): return left ** right
            if isinstance(node.op, ast.Mod): return sympy.Mod(left, right)
            raise unsupported(node.op)
        if isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name): raise unsupported(node.func)
            name = node.func.id
            if name not in functions:
                raise ValueError(
                    f'Function {name!r} is not allowed in mathematical expression '
                    f'{expression!r}.'
                )
            if node.keywords: raise unsupported(node)
            return functions[name](*[evaluate(arg) for arg in node.args])
        raise unsupported(node)

    try:
        tree = ast.parse(expression, mode='eval')
    except SyntaxError as exc:
        raise ValueError(f'Invalid mathematical expression {expression!r}.') from exc
    return evaluate(tree)


def dct_from_str(dct_str, sep=',', dtype='float'):
    '''
    Use to parse str into a dict,
    the str should be written in `k1=v1, k2=v2, ..., kn=vn`
    (separated by comma or other symbols defined by `sep`).
    '''
    splitted = [i.split('=') for i in dct_str.replace(' ', '').split(sep)]

    if dtype == 'float':
        return {k:float(v) for k, v in splitted}

    elif dtype == 'int':
        return {k:int(v) for k, v in splitted}

    else:
        return {k:v for k, v in splitted}


#%%

def split_coefficient(nID, sign):
    if len(nID.split(']')) > 1:
        coeff, ID = nID.split(']')[0].split('[')[1], nID.split(']')[1]
        try: return sign * float(coeff), ID
        except ValueError:
            if sign == 1: return coeff, ID
            elif sign == -1: return '-('+coeff+')', ID
    else:
        for i, letter in enumerate(nID):
            if letter != 'e' and letter.isalpha(): break
        if i:
            ID = nID[i:]
            n = sign * float(nID[:i])
        else:
            ID = nID
            n = sign
    return n, ID

def extract_coefficients(nIDs, dct, sign):
    for nID in nIDs:
        n, ID = split_coefficient(nID, sign)
        if ID in dct:
            raise ValueError('Components can only appear once in a reaction; '
                            f'multiple instances of {repr(ID)} found')
        dct[ID] = n

def str2dct(reaction) -> dict:
    reaction = reaction.replace(' ', '')
    left, right = reaction.split('->')
    reactants = left.split('+')
    products = right.split('+')
    dct = {}
    extract_coefficients(reactants, dct, -1)
    extract_coefficients(products, dct, 1)
    return dct

def dct2arr(dct, components):
    # arr = np.zeros(components.size)
    # cmp_index = components._index
    # for ID, coefficient in dct.items():
    #     arr[cmp_index[ID]] = coefficient
    # return arr
    return components.kwarray(dct)

def dct2list(dct, components):
    lst = [0] * components.size
    cmp_index = components._index
    for ID, coefficient in dct.items():
        lst[cmp_index[ID]] = coefficient
    return lst

def get_ic(cmps, conservation_for):
    '''
    Return conversion factors as a sympy matrix to solve for unknown stoichiometric coefficients.
    '''
    if conservation_for:
        from sympy import Matrix
        arr = getattr(cmps, 'i_'+conservation_for[0])
        for c in conservation_for[1:]:
            arr = np.vstack((arr, getattr(cmps, 'i_'+c)))
        return Matrix(arr.tolist())
    else: return None

def symbolize(coeff_dct, components, conserved_for, parameters):
    symbols, simplify, Matrix, solve = _load_sympy()
    n = sum([v in ('?', '-(?)') for v in coeff_dct.values()])
    if n > 0:
        unknowns = symbols('unknown0:%s' % n)
        i = 0
        v_arr = []
        IDs = sorted(coeff_dct)
        for cmp in IDs:
            if coeff_dct[cmp] in ('?', '-(?)'):
                v_arr.append('unknown%s' % i)
                i += 1
            else: v_arr.append(coeff_dct[cmp])
        v = Matrix([_parse_expression(i, parameters) if isinstance(i, str) else i
                    for i in v_arr])
        ic = get_ic(components.subgroup(IDs), conserved_for)
        if ic.shape[1] != v.shape[0]: ic = ic.T
        equations = [i for i in simplify(ic * v).as_expr() if not i.is_number]
        sol = solve(equations, unknowns)
        coeff_dct = dict(zip(IDs, v.subs(sol)))
        del unknowns
    else:
        isa = isinstance
        coeff_dct = {k: simplify(_parse_expression(v, parameters)) \
                     if isa(v, str) else v for k, v in coeff_dct.items()}
    return coeff_dct

def get_stoichiometric_coeff(reaction, ref_component, components, conserved_for, parameters):
    '''
    Parse input reaction to get array of symbolic expressions (or a function to return `numpy` array with parameters as kwargs) or `numpy` array of input values for stoichiometric coefficients.
    '''
    isa = isinstance
    coeff_dct = None

    if isa(reaction, np.ndarray):
        if len(reaction) == components.size: coeff = reaction
        else:
            raise ValueError("The array of stoichiometric coefficients must have "
                             "the same length as Components {repr(components))}.")
    elif isa(reaction, dict):
        if all([isa(v, (float, int)) for v in reaction.values()]):
            coeff = dct2arr(reaction, components)
        else:
            coeff_dct = reaction
    elif isa(reaction, str):
        coeff_dct = str2dct(reaction)
    else:
        raise ValueError("reaction must be either a str or a dict or an array; "
                         f"not a '{type(reaction).__name__}' object")
    if coeff_dct:
        coeff_dct = symbolize(coeff_dct, components, conserved_for, parameters)
        coeff = dct2list(coeff_dct, components)
    if ref_component:
        normalize_factor = abs(coeff[components.index(str(ref_component))])
        if isa(coeff, np.ndarray): coeff /= normalize_factor
        else: coeff[:] = [v/normalize_factor for v in coeff]
    return coeff


# %%

# =============================================================================
# Units of measure
# =============================================================================

def parse_unit(value):
    '''Parse user' input units to those that can be recognized by `pint`.'''
    return parse_lca_unit(value)
