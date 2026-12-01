(ns sb-distillation.dgm.model
  (:require [sb-distillation.physics.common :as physics]
            [sb-distillation.physics.transport :as transport])
  (:import [sb_distillation.physics.common LocalTransport]))

(defn prepare-coefficients
  "B_0 - Add the viscous permeability in m^2 to the shared tube coefficients.
  Inner diameter in m, finite and strictly positive in double precision."
  [{:keys [diameter] :as coefficients}]
  (assoc coefficients :b0 (physics/viscous-permeability diameter)))

(defn pressure-derivatives
  "dp_1/dz, dp_2/dz - DGM partial pressure derivatives in Pa/m for z
  increasing from source to receiver. Pressures in Pa, molar fluxes
  in mol/(m^2*s). Coefficients include B_0 in m^2 from prepare-coefficients.
  Both partial pressures are nonnegative and total pressure is positive."
  [{:keys [rt dk1 dk2 k12 b0] :as coefficients} p1 p2 n1 n2]
  (let [^LocalTransport local (physics/local-transport coefficients p1 p2)
        p (.-p local)
        x1 (.-x1 local)
        x2 (.-x2 local)
        d12 (transport/binary-diffusivity k12 p)
        g (physics/total-pressure-gradient coefficients (.-a local) n1 n2)
        mutual (/ (- (* x2 n1) (* x1 n2)) d12)
        p-b0-over-mu (/ (* p b0) (.-mu local))
        beta1 (/ (* x1 p-b0-over-mu) dk1)
        beta2 (/ (* x2 p-b0-over-mu) dk2)]
    [(- (* (- rt) (+ (/ n1 dk1) mutual)) (* beta1 g))
     (- (* (- rt) (- (/ n2 dk2) mutual)) (* beta2 g))]))
