"""AlloPred portado a Python 3 (MIT, Joe Greener).

Origen: https://github.com/jgreener64/allopred (Greener & Sternberg, 2015).
Cambios respecto al original:

- sintaxis Python 3;
- soporte de numeración de pockets de fpocket 4 (``pocket1_atm.pdb``) además
  de fpocket 2 (``pocket0_atm.pdb``);
- cálculo del SVM RBF en NumPy (sin binario ``svm_light``);
- API de función (``run``) además del CLI.

La lógica de pocket, NMA y features se conserva; los números del ejemplo
oficial se reproducen (ver ``tests/test_allopred_py3.py``).
"""
