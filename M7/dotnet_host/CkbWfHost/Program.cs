using System.Reflection;
using System.Runtime.Loader;
using System.Text.Json;

internal static class Program
{
    private sealed record Options(string Stage, string Assembly, string Workdir, string Dbdir);

    private static Options Parse(string[] args)
    {
        var values = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
        for (var i = 0; i < args.Length; i += 2)
        {
            if (i + 1 >= args.Length || !args[i].StartsWith("--", StringComparison.Ordinal))
                throw new ArgumentException("Arguments must be --name value pairs.");
            values[args[i][2..]] = args[i + 1];
        }
        return new Options(
            values["stage"].ToLowerInvariant(),
            Path.GetFullPath(values["assembly"]),
            Path.GetFullPath(values["workdir"]),
            Path.GetFullPath(values["dbdir"]));
    }

    private static void ConfigureResolver(string assemblyDirectory)
    {
        AssemblyLoadContext.Default.Resolving += (_, name) =>
        {
            var candidate = Path.Combine(assemblyDirectory, $"{name.Name}.dll");
            return File.Exists(candidate) ? AssemblyLoadContext.Default.LoadFromAssemblyPath(candidate) : null;
        };
    }

    private static void ConfigureNullLogger(string assemblyDirectory)
    {
        var commonPath = Path.Combine(assemblyDirectory, "CommonTools.dll");
        var loggingPath = Path.Combine(assemblyDirectory, "Microsoft.Extensions.Logging.Abstractions.dll");
        if (!File.Exists(commonPath) || !File.Exists(loggingPath))
            return;
        var logging = AssemblyLoadContext.Default.LoadFromAssemblyPath(loggingPath);
        var common = AssemblyLoadContext.Default.LoadFromAssemblyPath(commonPath);
        var logger = logging.GetType("Microsoft.Extensions.Logging.Abstractions.NullLogger")
            ?.GetProperty("Instance", BindingFlags.Public | BindingFlags.Static)
            ?.GetValue(null);
        var current = common.GetType("CommonTools.Logger")
            ?.GetProperty("Current", BindingFlags.Public | BindingFlags.Static);
        if (logger != null && current != null)
            current.SetValue(null, logger);
    }

    private static int RunWf1LiveChemblDownload(Assembly chemAssembly, string workdir)
    {
        var chemblType = chemAssembly.GetType("ChemicalFunctions.Chembl", throwOnError: true)!;
        var setId = chemblType.GetMethod("SetChemblId", BindingFlags.Public | BindingFlags.Static)
            ?? throw new MissingMethodException("ChemicalFunctions.Chembl", "SetChemblId");
        var fetch = chemblType.GetMethod("FetchChemblActivityData", BindingFlags.Public | BindingFlags.Static)
            ?? throw new MissingMethodException("ChemicalFunctions.Chembl", "FetchChemblActivityData");
        var save = chemblType.GetMethod("SaveChemblBioactivityData", BindingFlags.Public | BindingFlags.Static)
            ?? throw new MissingMethodException("ChemicalFunctions.Chembl", "SaveChemblBioactivityData");

        var downloadedCount = 0;
        foreach (var dir in Directory.GetDirectories(workdir))
        {
            var propPath = Path.Combine(dir, "Properties.txt");
            if (!File.Exists(propPath))
                continue;

            string? chemblId = null;
            foreach (var line in File.ReadAllLines(propPath))
            {
                if (line.StartsWith("ChemblId=", StringComparison.OrdinalIgnoreCase))
                {
                    chemblId = line["ChemblId=".Length..].Trim();
                    break;
                }
            }
            if (string.IsNullOrWhiteSpace(chemblId))
                continue;

            var name = Path.GetFileName(dir);
            var outTxt = Path.Combine(dir, $"{name}_Bioactivities.txt");
            IDictionary<string, object> bag = new Dictionary<string, object>();
            setId.Invoke(null, new object[] { bag, chemblId });
            var taskObj = fetch.Invoke(null, new object[] { bag })
                ?? throw new InvalidOperationException("FetchChemblActivityData returned null task.");
            var resultProp = taskObj.GetType().GetProperty("Result")
                ?? throw new InvalidOperationException("Task has no Result property.");
            var resBag = resultProp.GetValue(taskObj)
                ?? throw new InvalidOperationException("FetchChemblActivityData Result was null.");
            save.Invoke(null, new object[] { resBag, outTxt });
            if (File.Exists(outTxt) && new FileInfo(outTxt).Length > 0)
                downloadedCount++;
        }
        return downloadedCount;
    }

    private static (string Type, string Method) Resolve(string stage) => stage switch
    {
        "wf0" => ("FetchProteinData.Program", "PreparePropertiesForProteins"),
        "wf0-models" => ("FetchProteinData.Program", "PreparePropertiesForPdbModels"),
        "wf2" => ("ProcessChemblActivityData.Program", "PreprocessBioActivity"),
        "wf3" => ("ProvisionLigandsForDocking.Program", "ProvisionLigandsForDocking"),
        "wf4" => ("BuildFingerprintDatabase.Program", "BuildFingerprintDatabase"),
        "wf5" => ("PrecomputeFingerprints.Program", "PrecomputeFingerprints"),
        _ => throw new ArgumentException($"Unsupported stage: {stage}"),
    };

    private static object?[] Arguments(string stage, MethodInfo method, Options options)
    {
        if (stage is "wf0" or "wf0-models" or "wf2")
            return new object?[] { options.Workdir };
        if (stage == "wf3")
        {
            var arrayType = method.GetParameters()[1].ParameterType;
            var elementType = arrayType.GetElementType()
                ?? throw new InvalidOperationException("WF3 ligand parameter is not an array.");
            return new object?[] { options.Workdir, Array.CreateInstance(elementType, 0) };
        }
        return new object?[] { options.Dbdir, options.Workdir, "FP2" };
    }

    public static int Main(string[] args)
    {
        try
        {
            const string openBabelDir = @"C:\Program Files\OpenBabel-2.4.1";
            if (Directory.Exists(openBabelDir))
            {
                var curPath = Environment.GetEnvironmentVariable("PATH") ?? string.Empty;
                if (!curPath.Contains(openBabelDir, StringComparison.OrdinalIgnoreCase))
                    Environment.SetEnvironmentVariable("PATH", $"{openBabelDir};{curPath}");
            }
            var options = Parse(args);
            Directory.CreateDirectory(options.Workdir);
            Directory.CreateDirectory(options.Dbdir);
            var assemblyDirectory = Path.GetDirectoryName(options.Assembly)
                ?? throw new InvalidOperationException("Assembly directory is missing.");
            ConfigureResolver(assemblyDirectory);
            ConfigureNullLogger(assemblyDirectory);
            var assembly = AssemblyLoadContext.Default.LoadFromAssemblyPath(options.Assembly);
            var started = DateTimeOffset.UtcNow;

            if (options.Stage == "wf1")
            {
                var count = RunWf1LiveChemblDownload(assembly, options.Workdir);
                Console.WriteLine(JsonSerializer.Serialize(new
                {
                    status = "PASS",
                    stage = "wf1",
                    assembly = options.Assembly,
                    method = "ChemicalFunctions.Chembl.FetchChemblActivityData",
                    downloadedTargets = count,
                    startedAt = started,
                    completedAt = DateTimeOffset.UtcNow,
                }));
                return 0;
            }

            var target = Resolve(options.Stage);
            var type = assembly.GetType(target.Type, throwOnError: true)!;
            var method = type.GetMethod(
                target.Method,
                BindingFlags.Static | BindingFlags.NonPublic | BindingFlags.Public)
                ?? throw new MissingMethodException(target.Type, target.Method);
            method.Invoke(null, Arguments(options.Stage, method, options));
            Console.WriteLine(JsonSerializer.Serialize(new
            {
                status = "PASS",
                stage = options.Stage,
                assembly = options.Assembly,
                method = $"{target.Type}.{target.Method}",
                startedAt = started,
                completedAt = DateTimeOffset.UtcNow,
            }));
            return 0;
        }
        catch (TargetInvocationException ex)
        {
            Console.Error.WriteLine(ex.InnerException?.ToString() ?? ex.ToString());
            return 3;
        }
        catch (Exception ex)
        {
            Console.Error.WriteLine(ex);
            return 2;
        }
    }
}
