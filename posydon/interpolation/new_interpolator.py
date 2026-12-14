"""
Module implementing initial-final (IF) interpolation.

This module provides ``IFInterpolator``, POSYDON's tool for rapidly
predicting the outcome of a binary's evolution from its initial conditions
without having to run the full MESA/POSYDON simulation. Given a starting
primary mass, secondary mass, and orbital period, the interpolator:

1. **Classifies** the binary into a discrete outcome for each configured
   classification scheme (e.g. its mass-transfer type via
   ``interpolation_class``, and the compact-object type produced by a given
   supernova engine) using k-nearest-neighbors classifiers trained on a
   regularly-sampled grid of simulated binaries.
2. **Interpolates** the continuous final-value quantities associated with
   the predicted class (e.g. final masses, spins, orbital period) using
   barycentric interpolation over the Delaunay triangulation of the
   training grid restricted to that class. Binaries whose initial
   conditions fall outside the convex hull of their predicted class (or
   whose class has too few training points to triangulate) fall back to
   nearest-neighbor interpolation instead.

A single ``IFInterpolator`` instance can be trained from scratch on a pair
of ``PSyGrid`` objects (a training grid and a validation grid), which
automatically selects the best number of neighbors and normalization
scheme for each classifier and interpolant against the validation grid, or
loaded from a pretrained ``pkl`` file. Once trained or loaded, the
interpolator can be queried with a ``BinaryStar`` instance or a batch of
initial conditions via its ``evaluate`` method, and can be persisted to
disk with ``save``.

Familiarity with the overall system, which can be gained by referencing
section 3 of 2411.02376, is recommended to understand the classification
and interpolation scheme implemented here in detail.

Typical usage:

    # training
    interp = IFInterpolator(grids=[training_grid, validation_grid],
                             in_keys=["star_1_mass", "star_2_mass", "period_days"],
                             out_keys=out_keys, max_k=20)
    interp.train()
    interp.save("model.pkl")

    # loading and evaluating
    interp = IFInterpolator(load=True).load(filename="model.pkl")
    interpolated_values, classes, meta_data = interp.evaluate(binary)
"""

__authors__ = [
    "Philipp Moura Srivastava <philipp.msrivastava@northwestern.edu>",
]

import os
import pickle
import time
import warnings
from datetime import date

import numpy as np
from scipy.spatial import Delaunay
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import train_test_split

# ML Imports
from sklearn.neighbors import KNeighborsClassifier
from tqdm import tqdm

# POSYDON
from posydon.grids.psygrid import PSyGrid
from posydon.interpolation.constraints import (
    find_constraints_to_apply,
    sanitize_interpolated_quantities,
)
from posydon.interpolation.preprocessing import (
    IN_SCALING_OPTIONS,
    OUT_SCALING_OPTIONS,
    Transformer,
    find_normalization_evaluation_matrix,
)
from posydon.utils.gridutils import _get_grid_column, _get_grid_columns
from posydon.utils.interpolators import compress_all_labels, decompress_labels
from posydon.utils.posydonwarning import Pwarn

eps = 1.0e-16


class IFInterpolator:
    """ Class used to train interpolator and carry out interpolation. Familiarity with the over all system, which can
    be gained by referencing section 3 of 2411.02376, is required to understand the documentation
    """

    def __init__(self, grids = None, in_keys = None, out_keys = None, max_k = None, load = False, nearest_neighbor_mode = False, verbose = False):
        """ Class constructor

            Parameters
            ----------
            grids : list of PSyGrid
                Contains both the training grid and validation grid in the first and second postions, respectively
            in_keys: list of strings
                Contains the names of the parameters that define the input space
            out_keys: dict
                Keys correspond to classifiers to be trained, and values are a list of strings specifying which parameters
                are to be interpolated using the respective classifier
            max_k: int
                The maximum number of k that is considered when optimizing k for each classifier
        """

        self.verbose = verbose

        if type(grids) != list and not load:
            raise ValueError("Please provide a list of PSyGrids containing both a training and validation grid to train the interpolator")
        elif load:
            if self.verbose:
                print("Constructed in Loading Mode")
        else:
            self.in_keys = in_keys

            self.out_key_dict = out_keys
            self.continuous_out_keys = sum([k for k in list(out_keys.values()) if k is not None], []) # keys to be interpolated which correspond to numerical quantities
            self.discrete_out_keys = list(out_keys.keys()) # keys to be interpolated which correspond to discrete quantities
            self.constraints = find_constraints_to_apply(self.continuous_out_keys)

            # ============= checks =============
            if "interpolation_class" not in self.discrete_out_keys:
                raise ValueError("The key \"interpolation_class\" needs to be provided as one of the interpolation keys")

            self.max_k = max_k

            self.training_grid = self.preprocess_grid(grids[0], training_grid = True)
            self.validation_grid = self.preprocess_grid(grids[1])
            self.triangulate(self.training_grid)
            # =============== usage statistics variables ============
            self.outside_convex_hull = dict(zip(self.discrete_out_keys, [0] * len(self.discrete_out_keys)))
            self.inside_convex_hull = dict(zip(self.discrete_out_keys, [0] * len(self.discrete_out_keys)))

            # variable to control whether or not we are debugging
            self.nearest_neighbor_mode = False
            self.RNG = np.random.default_rng()

    def stats(self, _print = False):
        """ Returns statistics regarding the number of samples that were interpolated with their initial condition outside
        of the convex hull for its respective predicted class

            Parameters
            ----------
            _print: boolean
                Controls whether statistics are printed as well as returned as a dictionary

            Return Values
            -------------
            dict: a dictionary that has the percentage of points outside the convex hull for
            each classification scheme
        """
        percentages = []

        for key in self.discrete_out_keys:
            percentages.append(
                self.outside_convex_hull[key] / (self.outside_convex_hull[key] + self.inside_convex_hull[key])
            )
        if _print:
            print(f"Total of {sum(percentages) / len(percentages):.2f} outside of hull")

        return dict(zip(self.discrete_out_keys, percentages))

    def train(self):
        """ method used to find optimal hyperparamters for classification (k) and which normalization
        schemes work best for interpolation
        """

        self.is_training = True

        self.classifiers = dict(# Finding classification hyperparameters
            zip(
                self.discrete_out_keys,
                [self.find_hyperparameters(key) for key in tqdm(self.discrete_out_keys, desc = "Finding Classification Hyperparameters")]
            )
        )
        non_empty_out_keys = [k for k, v in self.out_key_dict.items() if len(v) > 0]
        self.out_scalers = dict(# Finding interpolation normalization schemes
            zip(
                non_empty_out_keys,
                [self.optimize_normalization(key) for key in tqdm(non_empty_out_keys, desc = "Finding Interpolation Hyperparameters")]
            )
        )
        self.is_training = False


    def interpolate(self, iv, klass, sn_model):
        """ a method which performs interpolation for a respective initial value and its
        predicted class (convex hull)

            Parameters
            ----------
            iv: np.ndarray (3,)
                an initial value containing the primary and secondary mass as well as the orbital period
            klass: string
                a predicted class label
            sn_model: string
                the specified super nova model being used
        """

        interpolated = []
        ics = {}
        weights = {}

        interpolation_class_ind = self.discrete_out_keys.index("interpolation_class")
        sn_class_ind = self.discrete_out_keys.index(sn_model)

        if self.is_training:
            key_class_ind = self.discrete_out_keys.index(self.__normalization_utils["key"])
            klass = [klass[key_class_ind]]
            classification_schemes = [self.__normalization_utils["key"]]
        else:
            interpolation_class_ind = self.discrete_out_keys.index("interpolation_class")
            sn_class_ind = self.discrete_out_keys.index(sn_model)
            klass = [klass[interpolation_class_ind], klass[sn_class_ind]]
            classification_schemes = ["interpolation_class", sn_model]

        for key, c in zip(classification_schemes, klass): # interpolating based in mass transfer type and supernova outcome separately

            triangulation = self.training_grid["triangulations"][key][c]

            simplex = -1 if triangulation == "1NN" else triangulation.find_simplex(iv)

            if simplex == -1 or self.nearest_neighbor_mode:
                interpolated.extend(
                    self.get_nearest_neighbor(iv, key)
                )
                self.outside_convex_hull[key] += 1
                continue
            else:
                self.inside_convex_hull[key] += 1

            vertices = triangulation.simplices[simplex]
            ics[key] = triangulation.points[vertices]

            class_inds = self.training_grid["class_inds"][key][c]

            final_values = np.array(self.training_grid["final_values"][key][class_inds][vertices].tolist())

            # ============= handling cases where nans exist in final values ==========
            nans = np.isnan(final_values)
            num_nans = nans.sum(axis = 0)
            not_nans = np.where((num_nans < 2) & (num_nans > 0))[0] # indices of dimensions that should not be nan despite containing nans in neighbors
            nans_tie = np.where(num_nans == 2)[0] # if there is a tie in the number of nans, we flip a coin to decide if output will be nan or not

            if self.verbose:
                print(final_values)

            for tie in nans_tie:
                coin = self.RNG.random() # draws from uniform distribution 0-1
                if coin > 0.5:
                    not_nans = np.append(not_nans, tie)

            # =============== performing general interpolation ==================

            if self.is_training:
                final_values = self.__normalization_utils["transform"].normalize(final_values)
            else:
                final_values = self.out_scalers[key]["transform"][c].normalize(final_values)

            barycentric_weights = self.compute_barycentric_coordinates(iv, triangulation.points[vertices])[..., np.newaxis]

            weights[key] = barycentric_weights

            i_values = np.sum(final_values * barycentric_weights, axis = 0)

            # =========== fixing those values that were interpolated to nan because they contained an acceptable amount of nans in neighbors =========
            for dim in not_nans:
                where_not_nan = np.where(nans[:, dim] == 0)
                nan_weights = barycentric_weights[where_not_nan]
                nan_weights /= nan_weights.sum()

                i_values[dim] = (final_values[:, dim][where_not_nan] * nan_weights[:, 0]).sum()

            if self.is_training:
                i_values = self.__normalization_utils["transform"].unnormalize(i_values[np.newaxis, ...])
            else:
                i_values = self.out_scalers[key]["transform"][c].unnormalize(i_values[np.newaxis, ...])

            interpolated.extend(i_values[0])


        meta_data = {
            "weights": weights,
            "ics": ics,
            "ic": iv,
            "interpolated": interpolated
        }

        return interpolated, meta_data

    def continuous_keys_for(self, sn_model):
        """Continuous output keys in the order evaluate() returns them for this SN model."""
        return (self.out_key_dict["interpolation_class"]
                + self.out_key_dict[f"S1_{sn_model}_CO_interpolation_class"])

    def evaluate(self, initial_values, sn_model = "SN_MODEL_v2_01"):
        """ The main method of the class used to classify and interpolate

            Parameters
            ----------
            initial_values: np.ndaarray
                starting stellar masses and orbital period in numpy array
            sn_model: string
                specifies supernova model to be used during interpolation

            Return Values
            -------------
            interpolated_values: np.ndarray
                contains all interpolated values, all classification schemes are concatenated into one array
            classes: np.ndarray
                a list of lists, each list has two classes. The first is the mass transfer type and the second
                is the compact object type which is used for the supernova
            n: list of dicts
                each dict containing meta data information about the interpolation such as
                neighbors used and distances found

        """

        if type(initial_values) != np.ndarray:
            initial_values = np.array([
                [initial_values.star_1.mass, initial_values.star_2.mass, initial_values.orbital_period]
            ])

        if self.classifiers is None:
            raise ValueError("Please find classifier hyperparameters before using interpolator")
        elif (initial_values <= 0).any():
            Pwarn("Starting stellar masses and orbital period must be greater than zero", "InterpolationWarning")

        sn_model_name = sn_model
        sn_model = f"S1_{sn_model}_CO_interpolation_class"
        interpolation_class_ind = self.discrete_out_keys.index("interpolation_class")

        classes = np.array([
            cl["classifier"].predict(cl["transform"].normalize(initial_values))
            for cl in (self.classifiers[k] for k in self.discrete_out_keys)]).T

        interpolated_values = []
        n = []

        # normalizing initial values
        normalized_initial_values = (np.log10(initial_values) - self.iv_min) / (self.iv_max - self.iv_min)

        # length of one interpolated row: during training only the key being optimized is interpolated
        if self.is_training:
            n_continuous = len(self.out_key_dict[self.__normalization_utils["key"]])
        else:
            n_continuous = len(self.continuous_keys_for(sn_model_name))

        for iv, klass in zip(normalized_initial_values, classes):
            if klass[interpolation_class_ind] == "initial_MT":
                # no interpolation for initial_MT; numeric outputs are NaN
                interpolated_values.append(np.full(n_continuous, np.nan))
                n.append(None)
                continue

            interpolated, meta_data = self.interpolate(iv, klass, sn_model)

            if not self.is_training:
                interpolated = self.apply_continuous_constraints(interpolated, sn_model)

            interpolated_values.append(interpolated)
            n.append(meta_data)

        interpolated_values = np.array(interpolated_values)

        classes = np.array(classes)

        return interpolated_values, classes, n

    def find_hyperparameters(self, klass):
        """ finds optimal k for a specified classifier

            Parameters
            ----------
            klass: string
                classifier to consider

            Return Values
            -------------
                dict: dict
                    contains classifier information and more
        """

        input_matrix = []
        """
        matrix that considers different number of neighbors with different
        in_scaling options
        """

        for k in range(1, self.max_k):
            row = []
            for opt in IN_SCALING_OPTIONS:
                row.append(
                    [k, opt]
                )
            input_matrix.append(row)

        kwargs = {
            "input_matrix": input_matrix,
            "self": self,
            "klass": klass
        }

        def kwargs_fnc(**kwargs):
            """ helper function handling passing of arguments for functions given
            to the preprocessing modules
            """

            kwargs = {
                "self": kwargs["kwargs"]["self"],
                "k": kwargs["item"][0],
                "scaling": kwargs["item"][1]
            }

            return kwargs

        def eval_fnc(self, k, scaling):
            """ the preprocessing module evaluates every point in input_matrix (specified above)
            which considers different input_scalings and numbers of neighbors. This function gives
            a score for each value of k paired with a normalization

                Parameters
                ----------
                k: int
                    number of neighbors used
                scaling: string
                    specifies normalization

                Return Values
                -------------
                bacc: float
                    an accuracy score
                stats: statistics used
            """

            validation_classifier = KNeighborsClassifier(n_neighbors = k, weights = "distance")

            training_initial_values = self.training_grid["initial_values"]

            transform = Transformer(training_initial_values, scaling, self.in_keys)
            training_initial_values = transform.normalize(training_initial_values)

            validation_classifier.fit(
                training_initial_values,
                self.training_grid["final_classes"][klass]
            )

            validation_initial_values = self.validation_grid["initial_values"]
            validation_initial_values = transform.normalize(validation_initial_values)
            predicted_classes = validation_classifier.predict(validation_initial_values)

            bacc = balanced_accuracy_score(
                self.validation_grid["final_classes"][klass],
                predicted_classes
            )

            return bacc, transform

        eval_matrix, stat_matrix = find_normalization_evaluation_matrix(eval_fnc, kwargs_fnc, kwargs) # getting matrix

        k_star = list(np.unravel_index(eval_matrix.argmax(), eval_matrix.shape)) # optimal number of neighbors

        classifier = KNeighborsClassifier(n_neighbors = k_star[0] + 1, weights = "distance") # defining classifier

        training_initial_values = self.training_grid["initial_values"]

        scaling = IN_SCALING_OPTIONS[k_star[1]]

        transform = Transformer(training_initial_values, scaling, self.in_keys)
        training_initial_values = transform.normalize(training_initial_values) # taking care of normalization

        classifier.fit(
            training_initial_values,
            self.training_grid["final_classes"][klass]
        ) # training classifier

        return {
            "classifier": classifier,
            "transform": stat_matrix[*k_star],
            "log": "log" in IN_SCALING_OPTIONS[k_star[1]],
            "k_star": k_star,
            "eval_matrix": eval_matrix
        }

    def optimize_normalization(self, key):
        """ method to find optimal normalization per class

            Parameters
            ----------
                key: string
                specifies parameter

            Return Values
            -------------
                dict: dict
                    interpolator information and more
        """

        input_matrix = []

        labels = np.unique(self.training_grid["final_classes"][key])
        labels = np.delete(labels, np.where(labels == "initial_MT")[0])

        for label in labels:
            row = []
            for opt in OUT_SCALING_OPTIONS:
                row.append(
                    [label, opt]
                )
            input_matrix.append(row)

        kwargs = {
            "input_matrix": input_matrix,
            "self": self,
            "key": key
        }

        def kwargs_fnc(**kwargs):
            """ helper function handling passing of arguments for functions given
            to the preprocessing modules
            """

            kwargs = {
                "self": kwargs["kwargs"]["self"],
                "key": kwargs["kwargs"]["key"],
                "klass": kwargs["item"][0],
                "scaling": kwargs["item"][1]
            }

            return kwargs

        def eval_fnc(self, key, klass, scaling):
            """ the preprocessing module evaluates every point in input_matrix (specified above)
            which considers different classes and output scalings. This function gives
            a score for each value of class label paired with a normalization

                Parameters
                ----------
                key: string
                    parameter considered
                klass: string
                    class label
                scaling: string
                    specifies normalization

                Return Values
                -------------
                errors: float
                    an accuracy score
                stats: statistics used
            """
            self.is_training = True
            self.scaling = scaling

            klass_inds = np.where(self.validation_grid["final_classes"][key] == klass)[0]
            training_final_values = self.training_grid["final_values"][key][self.training_grid["class_inds"][key][klass]]

            if klass_inds.shape[0] == 0:
                Pwarn(f"There were no classes for {key}")
                 # setting error as 0.0 since all scalings will be the same
                return [0.0] * len(self.out_key_dict[key]), Transformer(training_final_values, scaling, self.out_key_dict[key])

            self.__normalization_utils = {"transform": Transformer(training_final_values, scaling, self.out_key_dict[key]), "key": key}
            interpolated, classes, _ = self.evaluate(self.validation_grid["initial_values"][klass_inds])

            # binaries predicted as initial_MT get NaN rows from evaluate(); drop them from `interpolated`,
            # `classes` and the ground truth alike so the rows stay aligned
            ic_ind = self.discrete_out_keys.index("interpolation_class")
            keep = classes[:, ic_ind] != "initial_MT"
            classes = classes[keep]
            interpolated = interpolated[keep]
            predicted_klass_inds = np.where((classes[:, 0] == klass) | (classes[:, 1] == klass))[0]

            # needs to be fixed to include any arbitrary SN model but this will do for now
            ground_truth = self.validation_grid["final_values"][key][klass_inds][keep]

            if predicted_klass_inds.shape[0] == 0:
                Pwarn(f"There were no predicted classes for {key}")
                 # setting error as 0.0 since all scalings will be the same
                return [0.0] * len(self.out_key_dict[key]), Transformer(training_final_values, scaling, self.out_key_dict[key])

            # some interpolated and ground truth values will be NaN, e.g., keys describing CE phenomena are NaN if no CE
            # is present. NaNs are handled per key (not per row): a NaN in one key must not discard the whole binary
            pred = interpolated[predicted_klass_inds]
            gt = ground_truth[predicted_klass_inds]

            errors = np.abs((pred - gt) / (gt + eps)) # NaN wherever either side is NaN

            self.is_training = False

            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning) # all-NaN columns
                error_mean = np.nanmedian(errors, axis = 0)
            error_mean[np.isnan(error_mean)] = np.inf # keys with no valid validation samples

            return error_mean, Transformer(training_final_values, scaling, self.out_key_dict[key])

        eval_matrix, stat_matrix = find_normalization_evaluation_matrix(eval_fnc, kwargs_fnc, kwargs) # finding normalization

        no_valid = np.isinf(eval_matrix).all(axis = 1) # (labels, keys) True where no scaling could be scored
        if no_valid.any():
            Pwarn(f"{no_valid.sum()} (class, key) pairs for {key} had no valid validation samples under any "
                  f"scaling; defaulting to 'none'")

        opt = eval_matrix.argmin(axis = 1)

        transformers = []
        for l, kl in zip(labels, opt):
            scalings = [OUT_SCALING_OPTIONS[quant] for quant in kl]
            training_final_values = self.training_grid["final_values"][key][self.training_grid["class_inds"][key][l]]
            transformers.append(Transformer(training_final_values, scalings, self.out_key_dict[key]))

        return {
            "transform": dict(zip(labels, transformers)),
            "eval_matrix": eval_matrix,
            "label_dict": dict(zip(labels, np.arange(len(labels))))
        }

    # =================== helper methods below ===========================

    def preprocess_grid(self, grid, training_grid = False):
        """ method that takes PSyGrid object and processes it into nice
        numpy arrays and dictionaries

            Parameters
            ---------
            grid: PSyGrid
                grid
            training_grid: bool
                specifies whether this is a training grid (regularly sampled)

            Return Values
            -------------
            dict
                PSyGrid processed into dict such that it contains only information
                important to IF interpolation
        """

        interpolation_class = _get_grid_column(grid, "interpolation_class")
        final_values = _get_grid_columns(grid, self.continuous_out_keys)

        valid_inds = np.where(
            (interpolation_class != "not_converged") &
            (interpolation_class != "ignored_no_RLO") &
            (interpolation_class != "ignored_no_binary_history")
        )[0]

        initial_values = np.array(grid.initial_values[self.in_keys].tolist())[valid_inds]
        # determining if should interp in q
        if training_grid:
            self.interp_in_q = False

        initial_values = np.log10(initial_values + eps)

        if self.interp_in_q:
            initial_values[:, 1] = (10**initial_values[:, 1] - eps) / (10**initial_values[:, 0] - eps)

        if training_grid:
            self.iv_min = initial_values.min(axis = 0, keepdims = True)
            self.iv_max = initial_values.max(axis = 0, keepdims = True)

        class_inds = {}

        for key in self.discrete_out_keys:
            class_labels = np.unique(_get_grid_column(grid, key)[valid_inds])
            class_inds[key] = dict(zip(
                class_labels,
                [np.where(_get_grid_column(grid, key)[valid_inds] == label)[0] for label in class_labels]
            ))


        return {
            "initial_values": 10**initial_values,
            "normalized_initial_values": (initial_values - self.iv_min) / (self.iv_max - self.iv_min),
            "final_values": dict(zip(self.out_key_dict.keys(), [_get_grid_columns(grid, keys)[valid_inds] if len(keys) > 0 else [] for keys in self.out_key_dict.values()])), # np.array(grid.final_values[self.continuous_out_keys][valid_inds].tolist()),
            "final_classes": dict(zip(self.discrete_out_keys, _get_grid_columns(grid, self.discrete_out_keys)[valid_inds].T)),
            "class_inds": class_inds,
        }

    def triangulate(self, grid_dict):
        """ method that constructs Delaunay triangulations stored in class memory
        when given a grid

            Parameters
            ----------
            grid_dict: dict
                a dictionary containing grid information created with preprocess grid
                method

        """

        triangulations = {}

        for label_name in self.discrete_out_keys:
            classes = np.unique(grid_dict["final_classes"][label_name]).tolist()
            if "initial_MT" in classes:
                classes.remove("initial_MT")

            class_triangulations = {}

            for klass in classes:

                class_inds = grid_dict["class_inds"][label_name][klass]

                if class_inds.shape[0] < 5:
                    if self.verbose:
                        print(f"too few training samples for {klass} | labelname {label_name}")
                    class_triangulations[klass] = "1NN"
                else:

                    try:
                        normalized_initial_values = grid_dict["normalized_initial_values"]
                        class_triangulations[klass] = Delaunay(normalized_initial_values[class_inds])
                    except:
                        if self.verbose:
                            print(f"geometry wrong for {klass}, using 1NN | labelname {label_name}")
                        class_triangulations[klass] = "1NN"

            triangulations[label_name] = class_triangulations

        grid_dict["triangulations"] = triangulations

    def compute_barycentric_coordinates(self, point, coords):
        """ helper method that computes barycentric coordinates which are the weights to use
        for the nearest neighbors

            Parameters
            ----------
            point: np.ndarray
                initial values inside tetrahedral (we are trying to predict)
            coords: np.ndarray
                coordinates of neighbors which are vertices of tetrahedra

            Return Values
            -------------
            np.ndarray: weight for each coord
        """

        T = np.array([
            coords[0] - coords[3],
            coords[1] - coords[3],
            coords[2] - coords[3]
        ]) # our matrix
        T = T.T
        T_I = np.linalg.inv(T)

        r_a = point - coords[3]

        weights = (T_I @ r_a).tolist()

        weights.append(1 - weights[0] - weights[1] - weights[2])

        weights = np.array(weights) / sum(weights)

        return weights

    def get_nearest_neighbor(self, iv, key):
        """ finds the nearest neighbor in the training grid

            Parameters
            ----------
            iv: np.ndarray
                contains initial stellar masses and orbital period
            key: string
                specifies parameter

            Return Values
            -------------
                np.ndarray: output parameters of nearest neighbors
        """
        normalized_initial_values = self.training_grid["normalized_initial_values"]
        dists = np.sqrt(np.square(normalized_initial_values - iv).sum(axis = 1))
        sorted_inds = dists.argsort()

        return np.array(self.training_grid["final_values"][key][sorted_inds[0]].tolist())

    def apply_continuous_constraints(self, interpolated, sn_model):
        """ method that applies constraints to our outputs

            Parameters
            ----------
            interpolated: np.ndarray
                interpolated values
            sn_model: string
                specifies super nova model used

            Return Values
            -------------
            np.ndarray: contains interpolated values with constraints applied

        """
        keys = self.out_key_dict["interpolation_class"] + self.out_key_dict[sn_model]

        sanitized = sanitize_interpolated_quantities(
            dict(zip(keys, interpolated)),
            self.constraints, verbose=False
        )
        return np.array([sanitized[key] for key in keys])

    def save(self, filename):
        """
        Saves the IFInterpolator instance to a pickle file.

        Parameters
        ----------
        filename : str
            Path or filename where the object should be saved (e.g., 'interpolator.pkl').
        """

        if hasattr(self, "load_mode") and self.load_mode:
            if self.verbose:
                print("Cannot save interpolator after it has been loaded, only after it has been trained")
            return

        triangulations = self.training_grid.pop("triangulations", None)

        compress_all_labels(self.training_grid["final_classes"])


        try:
            with open(filename, 'wb') as f:
                pickle.dump(self, f, protocol=pickle.HIGHEST_PROTOCOL)
            if self.verbose:
                print(f"Successfully saved interpolator to {filename}")
        except Exception as e:
            if self.verbose:
                print(f"Error saving interpolator: {e}")
        finally:
            # Restore triangulations so the active in-memory object remains usable
            if triangulations is not None:
                self.training_grid["triangulations"] = triangulations

    def load(
        self,
        filename,
        sn_model = "SN_MODEL_v2_01",
        nearest_neighbor_mode = False,
        RNG = None):
        """
        Loads an IFInterpolator instance from a pickle file.
        """
        with open(filename, 'rb') as f:
            obj = pickle.load(f)

        # keeping only specified triangulations
        new_discrete_out_keys = []

        triangulation_keys = ["interpolation_class", "mt_history"]

        for k in obj.discrete_out_keys:
            if sn_model in k or k in triangulation_keys:
                new_discrete_out_keys.append(k)

        # decompress the class labels only for the schemes kept above; the rest
        # are never used after loading and would cost ~1.5 GB per process on HMS-HMS
        final_classes = obj.training_grid["final_classes"]
        for k in list(final_classes):
            if k in new_discrete_out_keys:
                final_classes[k] = decompress_labels(*final_classes[k])
            else:
                del final_classes[k]

        obj.load_mode = True
        obj.discrete_out_keys = new_discrete_out_keys
        obj.nearest_neighbor_mode = nearest_neighbor_mode
        obj.RNG = RNG if RNG is not None else np.random.default_rng()
        obj.verbose = self.verbose

        # Rebuild triangulations in memory after loading
        if hasattr(obj, "training_grid") and obj.training_grid is not None:
            obj.triangulate(obj.training_grid)

        return obj
