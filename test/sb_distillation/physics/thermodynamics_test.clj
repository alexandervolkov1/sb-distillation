(ns sb-distillation.physics.thermodynamics-test
  (:require [clojure.edn :as edn]
            [clojure.java.io :as io]
            [clojure.test :refer [deftest is testing]]
            [sb-distillation.physics.thermodynamics :as thermo]))

(deftest vapor-pressure-in-pascals-test
  (let [reference (edn/read-string (slurp (io/resource "fixtures/cpim-reference.edn")))]
    (is (< (abs (- (:saturation reference) (thermo/sb-liquid-vapor-pressure 973.15))) 1e-12))
    (is (< (abs (- (:solid-pressure-at-773.15 reference)
                   (thermo/sb-solid-vapor-pressure 773.15))) 1e-13)))
  (is (apply < (map thermo/sb-liquid-vapor-pressure [953.15 973.15 993.15 1058.0 1373.0])))
  (is (apply < (map thermo/sb-solid-vapor-pressure [723.15 773.15 783.15 823.15])))
  ;; Historical correlation values in Pa reproduced at stage-30.
  (doseq [[pressure cases]
          [[thermo/sb-liquid-vapor-pressure
            [[680 46.95409936083797] [700 64.24681994630762] [720 86.6066498986658]
             [800 251.19291899890038] [1050 2740.609119058229]]]
           [thermo/sb-solid-vapor-pressure
            [[450 0.028357088956790902] [500 0.23647173662011461]
             [510 0.3498555106056345] [550 1.5240362169917894]]]]
          [celsius expected] cases]
    (testing (str "Historical pressure at " celsius " degrees Celsius")
      (is (< (abs (- (/ (pressure (+ celsius 273.15)) expected) 1.0)) 1e-13)))))

(deftest vapor-pressure-in-torr-test
  (let [pa-per-torr (/ 101325.0 760.0)
        liquid-pressure #(/ (thermo/sb-liquid-vapor-pressure (+ % 273.15)) pa-per-torr)
        solid-pressure #(/ (thermo/sb-solid-vapor-pressure (+ % 273.15)) pa-per-torr)]
    (is (< (liquid-pressure 650.0) (liquid-pressure 700.0) (liquid-pressure 750.0)))
    (is (< (solid-pressure 450.0) (solid-pressure 500.0) (solid-pressure 550.0)))
    (is (< (abs (- (liquid-pressure 700.0) 0.48189078)) 1e-6))
    (is (< (abs (- (solid-pressure 500.0) 0.001773684)) 1e-7))))
