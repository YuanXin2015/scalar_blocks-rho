scalarBlockTableDir = Switch[
    $UserName,
    "dsd", "/data/dsd/sdpa-multicorrelators/tables-zzb-singlespin",
    "david.duffin", "/scratch/david.duffin/hyperion/data/tables-zzb-singlespin",
    (*"pkravchuk","/data/pkravchuk/hyperion/tables-zzb-singlespin"*)
    "pkravchuk", "/data/dsd/sdpa-multicorrelators/tables-zzb-singlespin",
    "dssimmon", "/groups/dssimmon/dsd/hyperion/data/tables-zzb-singlespin"
];

highPrecisionToString[x_] := Module[
    {digits = 32, padding = 10, s},
    s = StringTrim[
        StringInsert[
            StringJoin[
                Sequence[Table["0", {i, digits + 1}]],
                ToString[
                    Quotient[Round[10^(digits + padding) Abs[x]], 10^padding]]],
            ".", -(digits + 1)],
        "0" ..];
    If[s == ".", "0",
       StringJoin[
           If[x < 0, "-", ""], 
           If[StringTake[s, 1] == ".",
              StringJoin["0", s],
              s]]]];

zzbDerivTablePath[tableDir_, d_, delta12_, delta34_, L_, nmax_, keptPoleOrder_, order_] := StringJoin[
    tableDir,
    "/nmax",            ToString[nmax],
    "/zzbDerivTable-d", highPrecisionToString[d],
    "-delta12-",        highPrecisionToString[delta12],
    "-delta34-",        highPrecisionToString[delta34],
    "-L",               ToString[L],
    "-nmax",            ToString[nmax],
    "-keptPoleOrder",   ToString[keptPoleOrder],
    "-order",           ToString[order],
    ".m"];

error[msg_] := (Print[msg]; Exit[];);

(* Fail with an error message if a file doesn't exist *)
safeGet[file_] := Check[
    If[FileExistsQ[file],
       Get[file],
       error[file <> " does not exist. Exiting."]],
    error["Error occurred getting " <> file <> ". Exiting."]];

(* Fail with an error message if a file doesn't exist *)
safeImport[file_] := Check[
    If[FileExistsQ[file],
       Import[file],
       error[file <> " does not exist. Exiting."]],
    error["Error occurred importing " <> file <> ". Exiting."]];

safeExport[file_, expr_] := Module[
    {dir = DirectoryName[file]},
    If[!DirectoryQ[dir],
       If[ $OperatingSystem == "Unix",
           Run["mkdir -p -m 777 "<>dir];,
           CreateDirectory[dir,CreateIntermediateDirectories->True];
       ];
    ];
    Export[file, expr];
    If[ $OperatingSystem == "Unix",
        Run["chmod a+rw "<>file];
    ];
];

(* These are the newer tables with keptPoleOrder *)
derivPolTable[d_, delta12_, delta34_, L_, nmax_, keptPoleOrder_, order_] :=
    safeImport[zzbDerivTablePath[tableDir, d, delta12, delta34, L, nmax, keptPoleOrder, order]];
