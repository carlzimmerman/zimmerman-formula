"""Same live force comparison with outer radius equal to core plus 1.43 Mpc."""
import inspect
import finite

ns = vars(finite).copy()
source = inspect.getsource(finite.effective_mass) + inspect.getsource(finite.make_solver)
source = finite.replace(source, '6.5*np.arctan(x/6.5)',
                        '(1.+1430./core)*np.arctan(r/(core+1430.))')
source = finite.replace(source, '6.5*std::atan(z/6.5)',
                        '(1.+1430./core)*std::atan(r/(core+1430.))')
exec(compile(source+inspect.getsource(finite.main), 'fixed outer width', 'exec'), ns)

if __name__ == '__main__':
    ns['main']()
