
(ns sb-distillation-test
  (:require [clojure.test :refer [run-tests]]
            [sb-distillation.cpim.model-test]
            [sb-distillation.cpim.solver-test]
            [sb-distillation.dgm.model-test]
            [sb-distillation.experiments.time-grid-test]
            [sb-distillation.numerics.ode-test]
            [sb-distillation.numerics.root-test]
            [sb-distillation.physics.pure-vapor-test]
            [sb-distillation.physics.thermodynamics-test]
            [sb-distillation.physics.transport-test]
            [sb-distillation.solver-test]))

(defn -main
  [& _]
  (let [{:keys [fail error]} (run-tests 'sb-distillation.physics.transport-test
                                       'sb-distillation.cpim.model-test
                                       'sb-distillation.cpim.solver-test
                                       'sb-distillation.physics.thermodynamics-test
                                       'sb-distillation.dgm.model-test
                                       'sb-distillation.experiments.time-grid-test
                                       'sb-distillation.solver-test
                                       'sb-distillation.physics.pure-vapor-test
                                       'sb-distillation.numerics.ode-test
                                       'sb-distillation.numerics.root-test)]
    (when (pos? (+ fail error))
      (System/exit 1))))
