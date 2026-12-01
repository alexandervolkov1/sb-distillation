(ns sb-distillation.experiments.time-grid-test
  (:require [clojure.test :refer [deftest is]]
            [sb-distillation.experiments.time-grid :as grid]
            [sb-distillation.physics.pure-vapor :as pure]
            [sb-distillation.physics.thermodynamics :as thermo]
            [sb-distillation.solver :as solver]))

(deftest rrg-conversion-test
  (let [{:keys [regulator] :as study} grid/default-study]
    (is (zero? (grid/hydrogen-flow-ml-h regulator 0)))
    (doseq [[setting volume molar pressure]
            [[10 90.90  1.0496727220431614e-6 0.02010]
             [15 136.35 1.574509083064742e-6  0.02870]
             [20 181.80 2.099345444086323e-6  0.03680]
             [25 227.25 2.6241818051079037e-6 0.04465]
             [30 272.70 3.149018166129484e-6  0.05110]]]
      (let [problem (grid/binary-problem study setting 700 10.0)]
        (is (< (abs (- volume (grid/hydrogen-flow-ml-h regulator setting))) 1e-12))
        (is (< (abs (- molar (:hydrogen-molar-flow problem))) 1e-19))
        (is (= (* pressure (/ 101325.0 760.0)) (second (:outlet-state problem))))))))

(deftest binary-receiver-boundary-test
  (let [study grid/default-study
        receiver-pressure (grid/receiver-pressure study)]
    (is (< (abs (- 0.3498555106056345 receiver-pressure)) 1e-13))
    (doseq [temp (range 680 721)]
      (is (> (thermo/sb-liquid-vapor-pressure (+ temp 273.15)) receiver-pressure)))
    (doseq [model grid/models
            [temp diameter setting] [[680 6.0 30] [700 10.0 20] [720 12.0 10]]]
      (let [problem (grid/binary-problem study setting temp diameter)
            [p1 p2] (:outlet-state problem)
            {:keys [profile residual root-result status mass-flow]}
            (solver/solve problem {:model model})]
        (is (= receiver-pressure p1))
        (is (= (+ p1 p2) (solver/outlet-total-pressure problem)))
        (is (> (solver/outlet-total-pressure problem) p2))
        (is (= :success status (:status root-result)))
        (is (pos? mass-flow))
        (is (= {:z 0.5 :state [p1 p2]} (first profile)))
        (is (= 0.0 (:z (peek profile))))
        (is (<= (abs residual) 1e-3))
        (is (every? (comp solver/valid-pressure-state? :state) profile))))))

(deftest map-cache-key-test
  (let [study grid/default-study
        key (grid/cache-key study)]
    (doseq [changed [(assoc-in study [:regulator :max-n2-l-h] 1.0)
                     (assoc-in study [:regulator :h2-correction] 1.0)
                     (assoc-in study [:regulator :ref-temp] 273.15)
                     (assoc-in study [:regulator :ref-pressure] 1e5)
                     (assoc-in study [:gauge-torr 20] 0.04)
                     (assoc study :receiver-temp 785.15)
                     (assoc study :receiver-temp nil)
                     (assoc study :trap-pressure-drop 1.0)]]
      (is (not= key (grid/cache-key changed))))))

(deftest grid-worker-test
  (let [study (assoc grid/default-study
                     :settings-percent [0 20]
                     :temperature-c [699 700 1]
                     :diameter-tenths-mm [99 100 1])
        sequential (grid/calculate-grid (assoc study :workers 1))
        molar-flux pure/molar-flux
        pure-calls (atom 0)]
    (with-redefs [pure/molar-flux (fn [& args]
                                  (swap! pure-calls inc)
                                  (apply molar-flux args))]
      (is (= sequential (grid/calculate-grid (assoc study :workers 2))))
      (is (= 4 @pure-calls)))
    (is (= sequential (grid/calculate-grid study)))
    (is (= (grid/cache-key (assoc study :workers 1))
           (grid/cache-key (assoc study :workers 2))))
    (is (thrown-with-msg? clojure.lang.ExceptionInfo #"positive grid worker count"
                          (grid/calculate-grid (assoc study :workers 0))))
    (let [error (try
                  (grid/calculate-grid (assoc study :workers 2 :gauge-torr {}))
                  (catch clojure.lang.ExceptionInfo ex ex))]
      (is (instance? clojure.lang.ExceptionInfo error))
      (is (= {:setting-percent 20} (ex-data error))))))
