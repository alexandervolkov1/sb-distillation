(ns sb-distillation.solver-test
  (:require [clojure.edn :as edn]
            [clojure.java.io :as io]
            [clojure.test :refer [deftest is]]
            [sb-distillation.cpim.solver :as cpim]
            [sb-distillation.cpim.solver-test :refer [conditions]]
            [sb-distillation.dgm.model :as dgm]
            [sb-distillation.physics.transport :as transport]
            [sb-distillation.solver :as solver]))

(defn- baseline []
  (solver/prepare-problem transport/default-parameters conditions))

(defn- exception-data [f]
  (try (f) nil (catch clojure.lang.ExceptionInfo ex (ex-data ex))))

(deftest explicit-outlet-and-molar-feed-test
  (let [params transport/default-parameters
        legacy (baseline)
        ideal (solver/prepare-problem params (assoc conditions :sb4-outlet-pressure 0.0))
        molar-conditions (-> conditions
                             (dissoc :ref-volumetric-flow :ref-temp :ref-pressure)
                             (assoc :hydrogen-molar-flow (:hydrogen-molar-flow legacy)))
        molar (solver/prepare-problem params molar-conditions)
        receiver (solver/prepare-problem params (assoc molar-conditions :sb4-outlet-pressure 0.35))
        {:keys [rt dk1]} (:coefficients receiver)]
    (is (= legacy ideal))
    (is (= (dissoc ideal :hydrogen-throughput) molar))
    (is (= (/ (* dk1 (- (:p1-in receiver) 0.35)) (* rt (:length receiver)))
           (solver/molecular-flux-estimate receiver)))
    (doseq [model [:cpim :dgm]]
      (is (= (solver/solve legacy {:model model}) (solver/solve ideal {:model model})))
      (is (= (solver/solve ideal {:model model}) (solver/solve molar {:model model}))))
    (doseq [[key value] [[:sb4-outlet-pressure -0.01] [:sb4-outlet-pressure ##Inf]
                         [:hydrogen-molar-flow -0.01] [:hydrogen-molar-flow ##NaN]]]
      (is (= key (:parameter (exception-data #(solver/prepare-problem
                                              params (assoc molar-conditions key value)))))))))

(deftest model-selection-test
  (let [problem (baseline)
        cpim-result (cpim/solve problem)
        default-result (solver/solve problem)]
    (is (= :cpim (:model default-result)))
    (is (= default-result (solver/solve problem {:model :cpim})))
    (is (= cpim-result (dissoc default-result :model)))
    (is (= cpim-result (cpim/solve problem {:model :cpim})))
    (doseq [model [:unknown nil]]
      (is (= {:model model :supported-models [:cpim :dgm]}
             (exception-data #(solver/solve problem {:model model})))))
    (is (= {:model :dgm :supported-models [:cpim]}
           (exception-data #(cpim/solve problem {:model :dgm}))))))

(deftest dgm-baseline-test
  (let [problem (baseline)
        result (solver/solve problem {:model :dgm})
        {:keys [status model n1 residual z state profile mass-flow]} result
        dgm-problem (update problem :coefficients dgm/prepare-coefficients)
        trial (solver/evaluate-trial dgm/pressure-derivatives dgm-problem n1)]
    (is (= [:success :dgm 0.0] [status model z]))
    (is (= {:z (:length problem) :state (:outlet-state problem)} (first profile)))
    (is (= {:z z :state state} (peek profile)))
    (is (apply > (map :z profile)))
    (is (every? (comp solver/valid-pressure-state? :state) profile))
    (is (= (- (first state) (:p1-in problem)) residual))
    (is (<= (abs residual) (:residual-tol solver/default-solver-options)))
    (is (and (Double/isFinite mass-flow) (pos? mass-flow)))
    (is (= trial (select-keys result (keys trial))))))

(deftest dgm-baseline-agrees-with-independent-reference-test
  (let [reference (edn/read-string (slurp (io/resource "fixtures/dgm-reference.edn")))
        [_ p1 p2] (first (:profile reference))
        {:keys [n1 state mass-flow]} (solver/solve (baseline) {:model :dgm})]
    (is (< (abs (- (/ n1 (:n1 reference)) 1.0)) 3e-5))
    (is (< (abs (- (/ mass-flow (:mass-flow reference)) 1.0)) 3e-5))
    (is (< (abs (- (first state) p1)) 1.01e-3))
    (is (< (abs (- (second state) p2)) 2e-4))
    (is (< (abs (- (solver/distillation-time 0.5 mass-flow) (:time reference))) 7.0))))

(deftest model-identifies-failed-solutions-test
  (let [problem (baseline)
        options {:ode-options {:max-attempts 1}}]
    (doseq [model [:cpim :dgm]]
      (let [result (solver/solve problem (assoc options :model model))]
        (is (= [:failed :bracketing :integration-failed model]
               ((juxt :status :stage :reason :model) result)))))
    (is (= (cpim/solve problem options)
           (dissoc (solver/solve problem options) :model)))))

(deftest sequential-model-solves-preserve-prepared-problem-test
  (let [problem (baseline)
        original (baseline)
        results (atom {})]
    (doseq [model [:cpim :dgm :cpim :dgm]
            :let [result (solver/solve problem {:model model})]]
      (is (= [:success model] ((juxt :status :model) result)))
      (is (= original problem))
      (is (not (contains? (:coefficients problem) :b0)))
      (if-let [previous (get @results model)]
        (is (= previous result))
        (swap! results assoc model result)))))
