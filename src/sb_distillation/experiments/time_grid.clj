(ns sb-distillation.experiments.time-grid
  (:require [clojure.edn :as edn]
            [clojure.java.io :as io]
            [sb-distillation.physics.pure-vapor :as pure]
            [sb-distillation.physics.thermodynamics :as thermo]
            [sb-distillation.physics.transport :as transport]
            [sb-distillation.solver :as solver])
  (:import [java.nio.charset StandardCharsets]
           [java.nio.file Files StandardCopyOption]
           [java.security MessageDigest]
           [java.util HexFormat]
           [java.util.concurrent Callable ExecutionException Executors Future]))

(def default-study
  {:temperature-c [680 720 1]
   :diameter-tenths-mm [60 120 1]
   :settings-percent [0 10 20 30]
   :gauge-torr {10 0.02010, 15 0.02870, 20 0.03680, 25 0.04465, 30 0.05110}
   :regulator {:max-n2-l-h 0.9 :h2-correction 1.01
               :ref-temp 293.15 :ref-pressure 101325.0}
   :length 0.500
   :mass 0.500
   :receiver-temp 783.15
   :trap-pressure-drop 0.0
   :physical-parameters transport/default-parameters
   :solver-options solver/default-solver-options})

(def models [:cpim :dgm])

(defn hydrogen-flow-ml-h
  "V_dot_ref - Reference H2 volumetric flow in ml/h.
  Nitrogen full scale in l/h, H2 correction dimensionless, setting in percent."
  [{:keys [max-n2-l-h h2-correction]} setting-percent]
  (* 1000.0 max-n2-l-h h2-correction (/ setting-percent 100.0)))

(defn receiver-pressure
  "p_1(L) - Sb4 partial pressure in Pa above solid antimony.
  Receiver temperature in K. A nil temperature selects an ideal sink."
  [{:keys [receiver-temp]}]
  (if (some? receiver-temp) (thermo/sb-solid-vapor-pressure receiver-temp) 0.0))

(defn binary-problem
  "Prepare the binary experiment in SI from the RRG setting in percent,
  source temperature in °C and inner diameter in mm."
  [{:keys [regulator length gauge-torr trap-pressure-drop physical-parameters] :as study}
   setting-percent temp-c diameter-mm]
  (let [gauge (get gauge-torr setting-percent)]
    (when-not gauge
      (throw (ex-info "Missing gauge reading." {:setting-percent setting-percent})))
    (solver/prepare-problem
     physical-parameters
     (merge (select-keys regulator [:ref-temp :ref-pressure])
            {:temp (+ temp-c 273.15) :diameter (* diameter-mm 1e-3) :length length
             :ref-volumetric-flow (/ (hydrogen-flow-ml-h regulator setting-percent) 3.6e9)
             :sb4-outlet-pressure (receiver-pressure study)
             :gauge-pressure (* gauge (/ 101325.0 760.0))
             :trap-pressure-drop trap-pressure-drop}))))

(defn calculate-point
  "Compute one operating point. Inputs at the experiment boundary are °C,
  mm and RRG percent. Mass flow in kg/s, time in s and days, pressure in Pa."
  [{:keys [length mass regulator physical-parameters solver-options] :as study}
   model setting-percent temp-c diameter-mm]
  (let [temperature (+ temp-c 273.15)
        diameter (* diameter-mm 1e-3)
        point {:model model :setting-percent setting-percent :temp-c temp-c :diameter-mm diameter-mm
               :h2-flow (hydrogen-flow-ml-h regulator setting-percent)}
        [mass-flow pressure]
        (if (zero? setting-percent)
          (let [p-out (receiver-pressure study)]
            [(solver/sb-mass-flow
              (pure/molar-flux physical-parameters temperature diameter length p-out)
              (solver/cross-sectional-area diameter) (:sb4-molar-mass physical-parameters))
             p-out])
          (let [problem (binary-problem study setting-percent temp-c diameter-mm)
                result (solver/solve problem (assoc solver-options :model model))]
            (when-not (= :success (:status result))
              (throw (ex-info "Tube solve failed."
                              (merge point (select-keys result [:stage :reason :root-result])))))
            [(:mass-flow result) (solver/outlet-total-pressure problem)]))]
    (when-not (and (Double/isFinite mass-flow) (pos? mass-flow))
      (throw (ex-info "Expected finite positive mass flow." (assoc point :mass-flow mass-flow))))
    (let [seconds (solver/distillation-time mass mass-flow)]
      (when-not (and (Double/isFinite seconds) (pos? seconds))
        (throw (ex-info "Expected finite positive time." (assoc point :seconds seconds))))
      (assoc point :mass-flow mass-flow :outlet-pressure pressure
             :seconds seconds :days (/ seconds 86400.0)))))

(defn- inclusive-range [[start end step]]
  (range start (inc end) step))

(defn- get-row [^Future job]
  (try
    (.get job)
    (catch ExecutionException ex
      (throw (.getCause ex)))
    (catch InterruptedException ex
      (.interrupt (Thread/currentThread))
      (throw ex))))

(defn- parallel-rows [calculate-row rows workers]
  (let [pool (Executors/newFixedThreadPool (int (min workers (count rows))))]
    (try
      (let [jobs (mapv (fn [row]
                         (let [^Callable task (bound-fn [] (calculate-row row))]
                           (.submit pool task)))
                       rows)]
        (mapv get-row jobs))
      (finally
        (.shutdownNow pool)))))

(defn calculate-grid
  "Return ordered scalar time-map rows in the units of calculate-point.
  :workers is the maximum worker count. Use 1 for sequential calculation.
  The default uses the available processors up to 12 workers."
  [{:keys [temperature-c diameter-tenths-mm settings-percent] :as study}]
  (let [workers (get study :workers (min 12 (.availableProcessors (Runtime/getRuntime))))]
    (when-not (and (integer? workers) (<= 1 workers Integer/MAX_VALUE))
      (throw (ex-info "Expected a positive grid worker count." {:workers workers})))
    (let [rows (vec (for [feed settings-percent, t (inclusive-range temperature-c)] [feed t]))
          diameters (mapv #(/ % 10.0) (inclusive-range diameter-tenths-mm))
          calculate-row
          (fn [[feed t]]
            (into []
                  (mapcat (fn [diameter]
                            (when (.isInterrupted (Thread/currentThread))
                              (throw (InterruptedException. "Grid row interrupted.")))
                            (if (zero? feed)
                              (let [point (calculate-point study :cpim feed t diameter)]
                                [point (assoc point :model :dgm)])
                              (mapv #(calculate-point study % feed t diameter) models))))
                  diameters))]
      (into [] cat (if (or (= 1 workers) (< (count rows) 2))
                     (map calculate-row rows)
                     (parallel-rows calculate-row rows workers))))))

(def ^:private calculation-sources
  ["experiments/time_grid" "physics/pure_vapor" "physics/common" "physics/transport"
   "physics/thermodynamics" "cpim/model" "dgm/model" "solver" "numerics/ode" "numerics/root"])

(defn cache-key [study]
  (let [digest (MessageDigest/getInstance "SHA-256")]
    (doseq [part (cons (pr-str [(clojure-version) (dissoc study :workers)])
                       (map (fn [path]
                              (slurp (io/resource (str "sb_distillation/" path ".clj"))))
                            calculation-sources))]
      (.update digest (.getBytes (str part "\u0000") StandardCharsets/UTF_8)))
    (.formatHex (HexFormat/of) (.digest digest))))

(defn cached-grid
  "Calculate or reuse the scalar grid. Returns the grid and its original calculation time in s."
  [study directory]
  (let [key (cache-key study)
        file (io/file directory (str key ".edn"))]
    (if (.isFile file)
      (edn/read-string (slurp file))
      (let [start (System/nanoTime)
            rows (calculate-grid study)
            calculated {:rows rows :calculation-seconds (/ (- (System/nanoTime) start) 1e9)}]
        (io/make-parents file)
        (let [temp (Files/createTempFile (.toPath (.getParentFile file)) "grid-" ".tmp"
                                         (make-array java.nio.file.attribute.FileAttribute 0))]
          (try
            (spit (.toFile temp) (pr-str calculated))
            (Files/move temp (.toPath file)
                        (into-array java.nio.file.CopyOption
                                    [StandardCopyOption/REPLACE_EXISTING StandardCopyOption/ATOMIC_MOVE]))
            (finally (Files/deleteIfExists temp))))
        calculated))))
