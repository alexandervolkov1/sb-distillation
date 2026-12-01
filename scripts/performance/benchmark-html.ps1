param(
    [Parameter(Mandatory)][string]$Output,
    [ValidateRange(1, 100)][int]$Passes = 3
)

$ErrorActionPreference = 'Stop'
$out = (New-Item -ItemType Directory -Force $Output).FullName
$jvm = @('-J-Xms512m', '-J-Xmx512m')
$key = & clojure @jvm -M -e "(require '[sb-distillation.experiments.time-grid :as g]) (println (g/cache-key g/default-study))"
if ($LASTEXITCODE -ne 0 -or $key -cnotmatch '^[a-f0-9]{64}$') {
    throw "Could not determine the current grid cache key."
}
$cache = Join-Path (Get-Location) "target/distillation-maps/$key.edn"

function Measure-Render([string]$Mode, [int]$Pass) {
    $log = Join-Path $out "html-$Mode-$Pass.log"
    $stamp = if ($Mode -eq 'cached') { (Get-Item -LiteralPath $cache).LastWriteTimeUtc }
    $time = Measure-Command {
        & clojure @jvm -M:clay -r notebooks/sb_distillation/analysis.clj *> $log
        if ($LASTEXITCODE -ne 0) { throw "Clay failed. See $log." }
    }
    if (-not (Test-Path -LiteralPath $cache -PathType Leaf)) {
        throw "Missing scalar cache after HTML generation."
    }
    if ($stamp -and (Get-Item -LiteralPath $cache).LastWriteTimeUtc -ne $stamp) {
        throw "The cached render rewrote the scalar grid."
    }
    $contents = Get-Content -LiteralPath $cache -Raw
    $seconds = [regex]::Match($contents, ':calculation-seconds ([0-9.]+(?:E[-+]?\d+)?)\}$').Groups[1].Value
    if (-not $seconds) { throw "Missing recorded calculation time in $cache." }
    [pscustomobject]@{
        mode = $Mode
        pass = $Pass
        seconds = $time.TotalSeconds
        grid_seconds = [double]::Parse($seconds, [cultureinfo]::InvariantCulture)
        grid_key = $key
    }
}

$previous = Join-Path $out "original-$key.edn"
if (Test-Path -LiteralPath $cache) {
    Move-Item -LiteralPath $cache -Destination $previous
}
try {
    $results = @(
        foreach ($pass in 1..$Passes) {
            Measure-Render 'fresh' $pass
            if ($pass -lt $Passes) {
                Move-Item -LiteralPath $cache -Destination (Join-Path $out "fresh-$pass-$key.edn")
            }
        }
        foreach ($pass in 1..$Passes) {
            Measure-Render 'cached' $pass
        }
    )
    $results | Export-Csv -NoTypeInformation (Join-Path $out 'html.csv')
    $results
}
finally {
    if (Test-Path -LiteralPath $previous) {
        if (Test-Path -LiteralPath $cache) {
            Move-Item -LiteralPath $cache -Destination (Join-Path $out "recomputed-$key.edn")
        }
        Move-Item -LiteralPath $previous -Destination $cache
    }
}
