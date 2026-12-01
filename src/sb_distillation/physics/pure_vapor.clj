(ns sb-distillation.physics.pure-vapor
  (:require [sb-distillation.physics.common :as physics]
            [sb-distillation.physics.thermodynamics :as thermo]
            [sb-distillation.physics.transport :as transport]))

(defn molar-flux
  "N_1 - Steady pure Sb4 molar flux in mol/(m^2*s) from a saturated inlet.
  Temperature in K, inner diameter and length in m, outlet pressure in Pa
  (default zero). Positive flux corresponds to flow toward the receiver."
  ([params temp diameter length]
   (molar-flux params temp diameter length 0.0))
  ([{:keys [gas-const sb4-molar-mass] :as params} temp diameter length p-out]
   (when-not (and (number? p-out) (>= p-out 0.0) (Double/isFinite (double p-out)))
     (throw (ex-info "Invalid pure vapor outlet pressure." {:p-out p-out})))
   (let [p-in (thermo/sb-liquid-vapor-pressure temp)
         dp (- p-in p-out)
         dk (transport/knudsen-diffusivity params temp diameter sb4-molar-mass)
         mu (transport/sb4-viscosity params temp)
         b0 (physics/viscous-permeability diameter)]
     (/ (+ (* dk dp)
           (/ (* b0 dp (+ p-in p-out)) (* 2.0 mu)))
        (* gas-const temp length)))))
