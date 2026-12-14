module BasicNpt

open System
open System.IO
open System.Linq
open System.Threading.Tasks

[<Measure>]
type eV

[<Measure>]
type K

[<Measure>]
type J

[<Measure>]
type nm

[<Measure>]
type m

[<Measure>]
type Pa = J / m^3

module conversions =

    let jPerEV = 1.602_176_634e-19<J / eV>
    let nmPerM = 1e9<nm / m>

    let pressureConversion (pressure: float<Pa>) : float<eV / nm^3> =
        pressure / jPerEV / (nmPerM * nmPerM * nmPerM)

let kB: float<eV / K> = 8.617333262<eV / K> * (pown 10.0 -5)

let standardDeviation (xs: float<'a>[]) =
    let mean = Array.average xs
    let sumSqDiff = Array.sumBy (fun x -> (x - mean) * (x - mean)) xs
    sqrt (sumSqDiff / float xs.Length)

[<Struct>]
type Position =
    { X: float<nm>
      Y: float<nm>
      Z: float<nm> }

let inline private minImage (boxLength: float<nm>) (d: float<nm>) =
    let d = abs d % boxLength
    min d (boxLength - d)

type Position with
    member this.pbcDisplacement(other: Position, boxLength: float<nm>) : float<nm> =
        let dx = minImage boxLength (this.X - other.X)
        let dy = minImage boxLength (this.Y - other.Y)
        let dz = minImage boxLength (this.Z - other.Z)
        sqrt (dx * dx + dy * dy + dz * dz)

type Positions = Position array

type EnergyPositions =
    { mutable Positions: Positions // needed for volume code
      mutable Energy: float<eV>
      VolumeMovePositionBuffer: Positions }

type Potentials =
    // length -> energy
    abstract member Pairwise: float<nm> -> float<eV>
    // number density -> energy
    abstract member Tail: float<nm^-3> -> float<eV>

type LJPotentials(ε: float<eV>, σ: float<nm>, rCutoff: float<nm>) =
    interface Potentials with
        member this.Pairwise r : float<eV> =
            let a = pown (σ / r) 6
            4.0 * ε * (a * a - a)

        member this.Tail numberDensity : float<eV> =
            let a = (8.0 / 3.0) * Math.PI * numberDensity * ε * (σ * σ * σ)
            // I'd be curious as to if this would make any difference:
            //let b = (σ/rCutoff) |> fun ratio -> (1.0/3.0)*(pown ratio 9) - (pown ratio 3)
            let b = (pown (σ / rCutoff) 3)
            let c = (1.0 / 3.0) * (b * b * b) - b
            a * c

[<Struct>]
type MultithreadingConstants =
    {
      // Couldn't figure out in closed form how to express '1/Nth of the unique i,j pairs, so
      // Throwing up my hands and precompputing this
      // This is a little inelegant, but shrug emoji
      ThreadIndexBins: (int * int) array array }

// Need to be careful how multithreaded options are created
type MultithreadingConstants with
    member this.getThreads() = this.ThreadIndexBins.Length


[<Struct>]
type SimulationConstants =
    { Molecules: int
      Cycles: int
      InitialBoxLength: float<nm>
      Pressure: float<eV / nm^3>
      Temperature: float<K>
      MolecularPotential: Potentials
      CutoffRadius: float<nm>
      MaximumTranslationMovement: float<nm>
      MaximumVolumeLogChange: float
      MultiThreading: MultithreadingConstants option
      StatisticsEvaluationInterval: int
      FullStatisticsEvaluationCycles: int }

type VolumeMoveOutcome =
    | Accepted of newBoxLength: float<nm>
    | Rejected

type TranslationMoveOutcome =
    | Accepted
    | Rejected

type SimulationStatistics(cycles: int) =
    let mutable volumeMoveAttempts = 0
    let mutable volumeMoveSuccesses = 0
    let mutable translationalMoveAttempts = 0
    let mutable translationalMoveSuccesses = 0
    let boxLengthTimeseries = [| for _ in 1..cycles -> 0.0<nm> |]
    let mutable timeseriesCursor = 0

    member this.updateVolumeMoves(outcome: VolumeMoveOutcome) =
        volumeMoveAttempts <- volumeMoveAttempts + 1

        match outcome with
        | VolumeMoveOutcome.Accepted(_) -> volumeMoveSuccesses <- volumeMoveSuccesses + 1
        | VolumeMoveOutcome.Rejected -> ()

    // Not thread safe
    member this.updateTranslationalMoves(outcome: TranslationMoveOutcome) =
        translationalMoveAttempts <- translationalMoveAttempts + 1

        match outcome with
        | TranslationMoveOutcome.Accepted -> translationalMoveSuccesses <- translationalMoveSuccesses + 1
        | TranslationMoveOutcome.Rejected -> ()

    // Not thread safe
    member this.getMaybePVolumeSuccess() =
        if volumeMoveAttempts > 0 then
            (float32 volumeMoveSuccesses) / (float32 volumeMoveAttempts) |> Some
        else
            None

    member this.getMaybePTranslationalSuccess() =
        if translationalMoveAttempts > 0 then
            (float32 translationalMoveSuccesses) / (float32 translationalMoveAttempts)
            |> Some
        else
            None

    member this.getBoxLengthTimeseries() = boxLengthTimeseries

    member this.updateBoxLengthTimeseries(boxLength: float<nm>) =
        boxLengthTimeseries[timeseriesCursor] <- boxLength
        timeseriesCursor <- timeseriesCursor + 1



type NpTSimulation
    (sc: SimulationConstants, simulationGroupLabel: string option, randomSeed: int, logDirectory: DirectoryInfo) =
    let random = Random(randomSeed)

    let energy (boxLength: float<nm>) (positions: Positions) =
        let molecules = positions.Length
        let moleculesF = float positions.Length
        
        let pairwise =
            match sc.MultiThreading with
            | Some(mtc) ->
                let tasks =
                    seq {
                        for bin in mtc.ThreadIndexBins do
                            Task.Run(fun () ->
                                let mutable energy = 0.0<eV>

                                for idxA, idxB in bin do
                                    let displacement = positions[idxA].pbcDisplacement (positions[idxB], boxLength)

                                    if (displacement <= sc.CutoffRadius) then
                                        let pairwisePotential = sc.MolecularPotential.Pairwise displacement
                                        energy <- energy + pairwisePotential

                                energy)
                    }

                (Task.WhenAll tasks).GetAwaiter().GetResult() |> Array.sum
            | None ->
                let mutable energy = 0.0<eV>

                for idxA in 0 .. molecules - 1 do
                    // Bug is here - cutoff not respected
                    for idxB in idxA + 1 .. molecules - 1 do
                        let displacement = positions[idxA].pbcDisplacement (positions[idxB], boxLength)

                        if (displacement <= sc.CutoffRadius) then
                            let pairwisePotential = sc.MolecularPotential.Pairwise displacement
                            energy <- energy + pairwisePotential

                energy

        let tailInteractions =
            moleculesF / (boxLength * boxLength * boxLength)
            |> sc.MolecularPotential.Tail

        pairwise + moleculesF * tailInteractions

    let translationalMcMove
        selectedMolIdx
        (boxLength: float<nm>)
        (energyPositions: EnergyPositions)
        : TranslationMoveOutcome =

        let randX = random.NextDouble()
        let randY = random.NextDouble()
        let randZ = random.NextDouble()

        let translate (existingDimension: float<nm>) (rand: float) =
            let naiveTranslation =
                (existingDimension + 2.0 * (rand - 0.5) * sc.MaximumTranslationMovement) % boxLength

            if naiveTranslation < 0.0<nm> then
                boxLength - naiveTranslation
            else
                naiveTranslation

        let originalMolecule = energyPositions.Positions[selectedMolIdx]
        let u0 = energyPositions.Energy

        let translatedMolecule =
            { X = translate originalMolecule.X randX
              Y = translate originalMolecule.Y randY
              Z = translate originalMolecule.Z randZ }

        energyPositions.Positions[selectedMolIdx] <- translatedMolecule
        let u' = energy boxLength energyPositions.Positions

        let randE = random.NextDouble()
        let power = (-1.0 * (u' - u0) / (kB * sc.Temperature))


        if randE < exp power then
            energyPositions.Energy <- u'
            TranslationMoveOutcome.Accepted
        else
            energyPositions.Positions[selectedMolIdx] <- originalMolecule
            TranslationMoveOutcome.Rejected


    let volumeMcMove (boxLength: float<nm>) (energyPositions: EnergyPositions) : VolumeMoveOutcome =

        let v0 = boxLength * boxLength * boxLength

        let lnV' =
            log (v0 / 1.0<nm^3>)
            + (random.NextDouble() - 0.5) * sc.MaximumVolumeLogChange * 2.0

        let v' = 1.0<nm^3> * exp lnV'
        let deltaV = v' - v0
        let boxLength' = Math.Pow(v' / 1.0<nm^3>, 1.0 / 3.0) * 1.0<nm>
        // Would be interesting to see how expensive it is to reallocate entire new array each time
        let lengthRatio = boxLength' / boxLength
        // I suspect that multithreading is not actually performant but the binning should be handled in a pre-calculated
        // field on `sc`

        if boxLength' <= 2.0 * sc.CutoffRadius then
            failwith "Illegal state: box too small for sound periodic boundary condition"

        energyPositions.Positions
        |> Array.iteri (fun idx p ->
            let p' =
                { X = p.X * lengthRatio
                  Y = p.Y * lengthRatio
                  Z = p.Z * lengthRatio }

            energyPositions.VolumeMovePositionBuffer[idx] <- p')

        let beta = 1.0 / (kB * sc.Temperature)
        let u' = energy boxLength' energyPositions.VolumeMovePositionBuffer
        let deltaU = u' - energyPositions.Energy

        let power =
            (float sc.Molecules) * log (v' / v0)
            - beta * deltaU
            - beta * sc.Pressure * deltaV

        let rand = random.NextDouble()

        if rand > exp power then
            VolumeMoveOutcome.Rejected
        else
            energyPositions.Positions <- energyPositions.VolumeMovePositionBuffer
            energyPositions.Energy <- u'
            VolumeMoveOutcome.Accepted boxLength'

    let maybeLogFileName =
        simulationGroupLabel
        |> Option.map (fun label -> Path.Combine(logDirectory.FullName, $"{label}_{randomSeed}.log"))

    let writeLog (line: String) =
        maybeLogFileName
        |> Option.iter (fun logFileName -> File.AppendAllText(logFileName, line + "\n"))

    let displayProgress cycle boxLength (stats: SimulationStatistics) =
        let ptra = stats.getMaybePTranslationalSuccess () |> Option.get
        let pvol = stats.getMaybePVolumeSuccess () |> Option.get
        writeLog $"{cycle} | {boxLength} | {ptra} | {pvol}"

    let finalStatistics (stats: SimulationStatistics) =
        let truncatedTimeseries =
            stats.getBoxLengthTimeseries ()
            |> Array.rev
            |> Array.truncate sc.FullStatisticsEvaluationCycles

        let mu = Array.average truncatedTimeseries
        let sigma = standardDeviation truncatedTimeseries
        let pTraAcc = stats.getMaybePTranslationalSuccess () |> Option.get
        let pVolAcc = stats.getMaybePVolumeSuccess () |> Option.get

        writeLog (
            $"Final Statistics: Box Length Mean={mu}, Box Length Stdev={sigma}, PTraAcc={pTraAcc}, PVolAcc={pVolAcc}"
        )

    member this.externalLog line = writeLog line

    member this.monteCarloLoop(positions: Positions) =
        let mutable boxLength = sc.InitialBoxLength
        let stats = SimulationStatistics(sc.Cycles)

        if maybeLogFileName |> Option.filter File.Exists |> Option.isSome then
            failwith $"Labeled simulation job {maybeLogFileName} already exists"

        writeLog ("Simulation constants")
        writeLog (sc.ToString())

        let energyPositions =
            { Positions = positions
              Energy = energy boxLength positions
              VolumeMovePositionBuffer =
                Array.map
                    (fun _ ->
                        { X = 0.0<nm>
                          Y = 0.0<nm>
                          Z = 0.0<nm> })
                    positions }

        for cycle in 1 .. sc.Cycles do
            for step in 0 .. positions.Length do
                // Double check this
                let rand = random.Next(0, positions.Length + 1)

                if rand < positions.Length then
                    translationalMcMove rand boxLength energyPositions
                    |> stats.updateTranslationalMoves
                else
                    let outcome = volumeMcMove boxLength energyPositions
                    stats.updateVolumeMoves outcome

                    match outcome with
                    | VolumeMoveOutcome.Accepted newBoxLength -> boxLength <- newBoxLength
                    | _ -> ()

            stats.updateBoxLengthTimeseries boxLength

            if cycle % sc.StatisticsEvaluationInterval = 0 then
                displayProgress cycle boxLength stats

        finalStatistics stats
        (boxLength, stats)


let spacePositions (molecules: int) (boxLength: float<nm>) =
    let count = Math.Cbrt molecules |> ceil |> int
    let spacing = boxLength / (float count)

    seq {
        for xi in 0 .. count - 1 do
            for yi in 0 .. count - 1 do
                for zi in 0 .. count - 1 do
                    { X = (float xi) * spacing
                      Y = (float yi) * spacing
                      Z = (float zi) * spacing }
    }
    |> Seq.truncate molecules
    |> Seq.toArray

let getThreadIndexBins (positions: Positions) (cores: int) =
    seq {
        for i in 0 .. positions.Length - 1 do
            for j in i + 1 .. positions.Length - 1 do
                yield (i, j)
    }
    |> Seq.splitInto cores
    |> Seq.toArray


[<EntryPoint>]
let main args =
    for pRatio in [0.5; 1.0; 1.5] do
        for temperature in [250.0<K>; 300.0<K>; 350.0<K>] do
            let uncovertedPressure = 101325.0<J / m^3> * pRatio
            let pressure = conversions.pressureConversion uncovertedPressure
            let cutoffRadius = 0.34<nm> * 2.5
            let molecules = 150
            //let cycles = 8000
            let cycles = 500
            let initialBoxLength = 20.0<nm>

            let argonLjPotential =
                LJPotentials(120.0 * temperature * kB, 0.34<nm>, cutoffRadius)

            let sc: SimulationConstants =
                { Molecules = molecules
                  Cycles = cycles
                  InitialBoxLength = initialBoxLength
                  Pressure = pressure
                  Temperature = temperature
                  MolecularPotential = argonLjPotential
                  CutoffRadius = cutoffRadius
                  MaximumTranslationMovement = 0.5<nm> * 0.15
                  MaximumVolumeLogChange = 0.0298 * 0.15
                  MultiThreading = None
                  StatisticsEvaluationInterval = 100
                  //FullStatisticsEvaluationCycles = 2000 }
                  FullStatisticsEvaluationCycles = cycles / 2 }

            let logDirectory = DirectoryInfo("/Users/iain/code/fsharp-advent-2026/20261213")

            if args.Contains "multiple" then
                let simulations =
                    seq {
                        for randomSeed in 1000..1007 do
                            Task.Run(fun () ->
                                let pressureLabel = pRatio |> _.ToString() |> _.Replace(".", "-")
                                let simulation =
                                    NpTSimulation(sc, Some $"N{molecules}_{temperature}_{pressureLabel}", randomSeed, logDirectory)

                                try
                                    spacePositions molecules initialBoxLength |> simulation.monteCarloLoop |> ignore
                                with e ->
                                    Console.WriteLine $"Caught the following in seed {randomSeed}: {e}"
                                    simulation.externalLog $"Simulation prematurely exited with: {e}"
                                    ())
                    }

                let results = (Task.WhenAll simulations).GetAwaiter().GetResult() 
                ()
            else
                let randomSeed = 1000
                let simulation =
                    NpTSimulation(sc, None, randomSeed, logDirectory)

                spacePositions molecules initialBoxLength |> simulation.monteCarloLoop |> ignore 

    0
