(require '[clojure.java.io :as io]
         '[sb-distillation.experiments.time-grid :as grid]
         '[sb-distillation.solver :as solver])

(import '[com.sun.management ThreadMXBean]
        '[java.lang.management GarbageCollectorMXBean ManagementFactory])

(def study grid/default-study)
(def controls [[700 10 20] [680 6 30] [720 12 10] [680 12 10] [720 6 30]])
(def reference-points
  (for [t (range 680 721 5), d (range 6 13), setting [10 20 30]] [t d setting]))

(defn problem [[t d setting]]
  (grid/binary-problem study setting t d))

(defn checked-solve [problem options]
  (let [result (solver/solve problem options)]
    (assert (= :success (:status result)) (pr-str result))
    result))

(defn counters []
  (let [threads (ManagementFactory/getThreadMXBean)
        collectors (ManagementFactory/getGarbageCollectorMXBeans)]
    {:allocated-bytes (when (and (instance? ThreadMXBean threads)
                                 (.isThreadAllocatedMemoryEnabled ^ThreadMXBean threads))
                        (.getTotalThreadAllocatedBytes ^ThreadMXBean threads))
     :gc-count (reduce + (map #(.getCollectionCount ^GarbageCollectorMXBean %) collectors))
     :gc-ms (reduce + (map #(.getCollectionTime ^GarbageCollectorMXBean %) collectors))}))

(defn measure [label f]
  (let [before (counters)
        start (System/nanoTime)
        result (f)
        seconds (/ (- (System/nanoTime) start) 1e9)
        after (counters)]
    (prn (merge label {:seconds seconds}
                (into {} (for [[k end] after :when (some? end)]
                           [k (- end (before k))]))))
    (flush)
    result))

(defn warmup [passes]
  (let [problems (mapv problem reference-points)]
    (dotimes [_ passes]
      (doseq [model grid/models, p problems]
        (checked-solve p {:model model})))))

(defn micro [passes]
  (let [problems (mapv problem reference-points)]
    (doseq [pass (range passes), model grid/models
            :let [options {:model model}]]
      (doseq [point controls :let [p (problem point)]]
        (measure {:case :single :model model :point point :pass (inc pass) :calls 12}
                 #(dotimes [_ 12] (checked-solve p options))))
      (measure {:case :reference :model model :pass (inc pass) :calls (count problems)}
               #(doseq [p problems] (checked-solve p options))))))

(defn dense [passes workers path]
  (let [conditions (assoc study :workers workers)
        reference (when (.isFile (io/file path)) (slurp path))]
    (loop [pass 1, expected reference]
      (when (<= pass passes)
        (let [result (measure {:case :dense :workers workers :pass pass}
                              #(grid/calculate-grid conditions))
              encoded (pr-str result)]
          (assert (= 20008 (count result)))
          (if expected
            (assert (= expected encoded) "Dense grid diverged from the saved reference.")
            (do (io/make-parents path) (spit path encoded)))
          (recur (inc pass) encoded))))))

(defn profiles [path]
  (let [results (into {} (for [model grid/models, point reference-points]
                           [[model point] (checked-solve (problem point) {:model model})]))
        encoded (pr-str results)]
    (if (.isFile (io/file path))
      (do (assert (= (slurp path) encoded) "Control profiles diverged.")
          (println "Identical complete profiles and diagnostics:" (count results)))
      (do (io/make-parents path) (spit path encoded)))))

(let [[mode warmups passes extra path] *command-line-args*
      warmups (parse-long warmups)
      passes (parse-long passes)]
  (prn {:mode mode :warmups warmups :passes passes
        :clojure (clojure-version)
        :jvm (System/getProperty "java.runtime.version")
        :jvm-args (vec (.getInputArguments (ManagementFactory/getRuntimeMXBean)))
        :logical-processors (.availableProcessors (Runtime/getRuntime))})
  (warmup warmups)
  (case mode
    "micro" (micro passes)
    "dense" (dense passes (parse-long extra) path)
    "profiles" (profiles extra)
    "profile" (warmup passes)))
