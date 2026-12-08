"""Unit tests of posydon/grids/downsampling.py
"""

__authors__ = [
    "Matthias Kruckow <Matthias.Kruckow@unige.ch>"
]

# import the module which will be tested
import posydon.grids.downsampling as totest

# aliases
np = totest.np

from inspect import isclass, isroutine

# import other needed code for the tests, which is not already imported in the
# module you like to test
from pytest import fixture, raises, warns

from posydon.utils.posydonwarning import InappropriateValueWarning


# define test classes collecting several test functions
class TestElements:
    # check for objects, which should be an element of the tested module
    def test_dir(self):
        elements = {'Pwarn', 'TrackDownsampler', '__authors__',\
                    '__builtins__', '__cached__', '__doc__', '__file__',\
                    '__loader__', '__name__', '__package__', '__spec__', 'np',\
                    'rescale_from_0_to_1', 'sys'}
        totest_elements = set(dir(totest))
        missing_in_test = elements - totest_elements
        assert len(missing_in_test) == 0, "There are missing objects in "\
                                          +f"{totest.__name__}: "\
                                          +f"{missing_in_test}. Please "\
                                          +"check, whether they have been "\
                                          +"removed on purpose and update "\
                                          +"this unit test."
        new_in_test = totest_elements - elements
        assert len(new_in_test) == 0, "There are new objects in "\
                                      +f"{totest.__name__}: {new_in_test}. "\
                                      +"Please check, whether they have been "\
                                      +"added on purpose and update this "\
                                      +"unit test."

    def test_instance_rescale_from_0_to_1(self):
        assert isroutine(totest.rescale_from_0_to_1)

    def test_instance_TrackDownsampler(self):
        assert isclass(totest.TrackDownsampler)


class TestFunctions:
    # test functions
    def test_rescale_from_0_to_1(self):
        # missing argument
        with raises(TypeError, match="missing 1 required positional "\
                                     +"argument: 'array'"):
            totest.rescale_from_0_to_1()
        # bad input
        with raises(ValueError, match="Scaler works for matrices only."):
            totest.rescale_from_0_to_1(None)
        # examples
        test_values = [[0, 1, 3, -1], [0.5, 2, 3, -2], [0.4, 1.5, 3, -1]]
        norm_values = [[0.0, 0.0, 0.0, 1.0], [1.0, 1.0, 0.0, 0.0],\
                       [0.8, 0.5, 0.0, 1.0]]
        min_values = [0.0, 1.0, 3.0, -2.0]
        max_values = [0.5, 2.0, 3.0, -1.0]
        assert np.allclose(totest.rescale_from_0_to_1(test_values),\
                              np.array(norm_values))
        arr, minima, maxima = totest.rescale_from_0_to_1(test_values,\
                                                         return_minmax=True)
        assert np.allclose(arr, np.array(norm_values))
        assert np.allclose(minima, np.array(min_values))
        assert np.allclose(maxima, np.array(max_values))


class TestTrackDownsampler:
    @fixture
    def independent_sample(self):
        return np.array([0.0, 0.1, 1.0, 1.2])

    @fixture
    def dependent_sample(self):
        return np.array([[1.1, 0.0], [1.0, 0.1], [0.7, 0.5], [0.1, 0.1]])

    @fixture
    def norm_dependent_sample(self, dependent_sample):
        return totest.rescale_from_0_to_1(dependent_sample)

    @fixture
    def TrackDownsampler(self, independent_sample, dependent_sample):
        # initialize an instance of the class with defaults
        return totest.TrackDownsampler(independent_sample, dependent_sample)

    # test the TrackDownsampler class
    def test_init(self, independent_sample, dependent_sample,\
                  norm_dependent_sample, TrackDownsampler):
        assert isroutine(TrackDownsampler.__init__)
        # check that the instance is of correct type and all code in the
        # __init__ got executed: the elements are created and initialized
        assert TrackDownsampler.verbose == False
        assert TrackDownsampler.keep == None
        assert np.allclose(TrackDownsampler.t, independent_sample)
        assert np.allclose(TrackDownsampler.X, norm_dependent_sample)
        # examples: dependend is 1D
        test_TrackDownsampler = totest.TrackDownsampler([0.0, 0.1], [1.0, 2.0])
        assert np.allclose(test_TrackDownsampler.t, np.array([0.0, 0.1]))
        assert np.allclose(test_TrackDownsampler.X, np.array([[0.0], [1.0]]))
        # bad input
        with raises(ValueError, match="`independent` is not iterable."):
            test_TrackDownsampler = totest.TrackDownsampler(None, None)
        with raises(ValueError, match="`independent` should be "\
                                      +"one-dimensional."):
            test_TrackDownsampler = totest.TrackDownsampler([[], []], None)
        with raises(IndexError, match="list index out of range"):
            test_TrackDownsampler = totest.TrackDownsampler([], None)
        with raises(ValueError, match="`dependent` is not iterable."):
            test_TrackDownsampler = totest.TrackDownsampler([0.0], None)
        with raises(ValueError, match="Number of dimensions in `dependent` "\
                                      +"> 2."):
            test_TrackDownsampler = totest.TrackDownsampler([0.0], [[[], []],\
                                                                    [[], []]])
        with raises(ValueError, match="`independent` should be strictly "\
                                      +"increasing."):
            test_TrackDownsampler = totest.TrackDownsampler([0.0, 0.0],\
                                                            [1.0, 2.0])

    def test_say(self, TrackDownsampler, capsys):
        assert isroutine(TrackDownsampler.say)
        # missing argument
        with raises(TypeError, match="missing 1 required positional "\
                                     +"argument: 'message'"):
            TrackDownsampler.say()
        # examples
        TrackDownsampler.say("Test")
        assert capsys.readouterr().out == ""
        TrackDownsampler.verbose = True
        TrackDownsampler.say("Test")
        assert capsys.readouterr().out == "Test\n"

    def test_rescale(self, dependent_sample, TrackDownsampler):
        assert isroutine(TrackDownsampler.rescale)
        # examples
        TrackDownsampler.X = dependent_sample
        TrackDownsampler.minima = None
        TrackDownsampler.maxima = None
        arr, minima, maxima = totest.rescale_from_0_to_1(dependent_sample,\
                                                         return_minmax=True)
        TrackDownsampler.rescale()
        assert np.allclose(arr, TrackDownsampler.X)
        assert np.allclose(minima, TrackDownsampler.minima)
        assert np.allclose(maxima, TrackDownsampler.maxima)

    def test_extract_downsample(self, independent_sample, dependent_sample,\
                                norm_dependent_sample, TrackDownsampler):
        assert isroutine(TrackDownsampler.extract_downsample)
        # examples
        for k in [None, independent_sample<1.0]:
            TrackDownsampler.keep = k
            t, X = TrackDownsampler.extract_downsample()
            assert np.allclose(t, independent_sample[k])
            assert np.allclose(X, dependent_sample[k, :])
            t, X = TrackDownsampler.extract_downsample(scale_back=False)
            assert np.allclose(t, independent_sample[k])
            assert np.allclose(X, norm_dependent_sample[k, :])

    def test_find_downsample(self, TrackDownsampler, capsys):
        assert isroutine(TrackDownsampler.find_downsample)
        # examples: keep all
        TrackDownsampler.find_downsample()
        for k in TrackDownsampler.keep:
            assert k
        # examples: keep only edges
        with warns(InappropriateValueWarning, match="`max_err` >= 1.0 is "\
                                                    +"like disabling "\
                                                    +"downsampling."):
            TrackDownsampler.find_downsample(max_err=1.0)
            for (i, k) in enumerate(TrackDownsampler.keep):
                if ((i==0) or (i+1==len(TrackDownsampler.keep))):
                    assert k == True
                else:
                    assert k == False
        # examples: max_err can skip element 1; max_interval may keeps it
        for mi in [None, 1.0, 0.99, -0.85, -0.8]:
            TrackDownsampler.find_downsample(max_err=0.12, max_interval=mi)
            for (i, k) in enumerate(TrackDownsampler.keep):
                if ((i==1) and ((mi is None) or (mi>=1.0) or (mi<=-1.0/1.2))):
                    assert k == False
                else:
                    assert k == True
        # bad input
        with raises(ValueError, match="`max_err` must be a non-negative "\
                                      +"finite number."):
            TrackDownsampler.find_downsample(max_err=-1.0)
        with raises(ValueError, match="`max_err` must be a non-negative "\
                                      +"finite number."):
            TrackDownsampler.find_downsample(max_err=np.inf)
        # examples: weights
        n_cols = TrackDownsampler.X.shape[1]
        TrackDownsampler.find_downsample(max_err=0.12)
        keep_no_weights = TrackDownsampler.keep.copy()
        TrackDownsampler.find_downsample(max_err=0.12,\
                                         weights=np.ones(n_cols))
        assert np.array_equal(TrackDownsampler.keep, keep_no_weights)
        # zero weights: all errors vanish, keep only edges
        TrackDownsampler.find_downsample(max_err=0.12,\
                                         weights=np.zeros(n_cols))
        assert np.sum(TrackDownsampler.keep) == 2
        # large weights: keep at least as many as without weights
        TrackDownsampler.find_downsample(max_err=0.12,\
                                         weights=np.full(n_cols, 100.0))
        assert np.all(TrackDownsampler.keep[keep_no_weights])
        # the rescaled data are not modified by the weights
        assert np.all((TrackDownsampler.X >= 0.0)\
                      & (TrackDownsampler.X <= 1.0))
        # bad weights
        with raises(ValueError, match="`weights` must have one value per "\
                                      +"dependent column."):
            TrackDownsampler.find_downsample(max_err=0.12,\
                                             weights=np.ones(n_cols+1))
        for w in [-1.0, np.inf]:
            with raises(ValueError, match="`weights` must be non-negative "\
                                          +"and finite."):
                TrackDownsampler.find_downsample(max_err=0.12,\
                                                 weights=np.full(n_cols, w))

    def test_find_downsample_force_keep(self):
        # a forced row splits a segment that was within tolerance: the rows
        # around it must be re-checked, otherwise the error bound is violated
        t = np.arange(6.0)
        y = np.array([0.0, 0.15, 0.3, 0.45, 1.0, 1.0])
        TD = totest.TrackDownsampler(t, y)
        TD.find_downsample(max_err=0.2)
        assert np.array_equal(np.flatnonzero(TD.keep), [0, 5])
        force_keep = np.zeros(6, dtype=bool)
        force_keep[3] = True
        TD.find_downsample(max_err=0.2, force_keep=force_keep)
        assert np.array_equal(np.flatnonzero(TD.keep), [0, 3, 4, 5])
        for (i, j) in [(0, 3), (3, 4), (4, 5)]:
            interp = np.interp(t[i:j+1], t[[i, j]], TD.X[[i, j], 0])
            assert np.max(np.abs(interp - TD.X[i:j+1, 0])) <= 0.2
        # forced rows are kept even without downsampling tolerance hits
        force_keep[1] = True
        TD.find_downsample(max_err=0.99, force_keep=force_keep)
        assert TD.keep[1] and TD.keep[3]
        t_ds, _ = TD.downsample(max_err=0.99, force_keep=force_keep)
        assert set([1.0, 3.0]).issubset(set(t_ds))
        # bad input
        for bad in [np.zeros(5, dtype=bool), np.zeros(6)]:
            with raises(ValueError, match="`force_keep` must be a boolean "\
                                          +"array with one value per row."):
                TD.find_downsample(max_err=0.2, force_keep=bad)

    def test_downsample(self, independent_sample, dependent_sample, TrackDownsampler):
        assert isroutine(TrackDownsampler.downsample)
        # examples
        t, X = TrackDownsampler.downsample()
        assert np.allclose(t, independent_sample)
        assert np.allclose(X, dependent_sample)
        t, X = TrackDownsampler.downsample(max_err=0.12, weights=np.zeros(\
                   TrackDownsampler.X.shape[1]))
        assert len(t) == 2
