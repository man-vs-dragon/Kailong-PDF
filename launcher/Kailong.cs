using System;
using System.Diagnostics;
using System.IO;
using System.Reflection;
using System.Text;
using System.Windows.Forms;

[assembly: AssemblyTitle("kailong")]
[assembly: AssemblyProduct("kailong")]
[assembly: AssemblyDescription("Atomic pair distribution function refinement")]
[assembly: AssemblyVersion("4.0.0.0")]

internal static class Kailong
{
    // Encode a single argument for the Windows C runtime without going through cmd.exe.
    private static string Quote(string value)
    {
        var arg = new StringBuilder("\"");
        int slashes = 0;
        foreach (char c in value)
        {
            if (c == '\\')
            {
                slashes++;
                continue;
            }
            arg.Append('\\', c == '"' ? 2 * slashes + 1 : slashes);
            arg.Append(c);
            slashes = 0;
        }
        return arg.Append('\\', 2 * slashes).Append('"').ToString();
    }

    private static int Error(string message)
    {
        MessageBox.Show(message, "kailong", MessageBoxButtons.OK, MessageBoxIcon.Error);
        return 1;
    }

    [STAThread]
    private static int Main(string[] args)
    {
        try
        {
            string root = AppDomain.CurrentDomain.BaseDirectory;
            string app = Environment.GetEnvironmentVariable("KAILONG_GSAS");
            if (String.IsNullOrWhiteSpace(app))
            {
                string[] locations = {Path.Combine(root, "..", "App"),
                    Environment.GetEnvironmentVariable("CONDA_PREFIX"),
                    @"C:\GSAS-II\App", @"D:\GSAS-II\App", @"E:\GSAS-II\App", @"F:\GSAS-II\App"};
                foreach (string candidate in locations)
                {
                    if (!String.IsNullOrWhiteSpace(candidate) &&
                        Directory.Exists(Path.Combine(candidate, "GSAS-II")) &&
                        File.Exists(Path.Combine(candidate, "pythonw.exe")) &&
                        File.Exists(Path.Combine(candidate, "python.exe")))
                    {
                        app = candidate;
                        break;
                    }
                }
            }
            if (String.IsNullOrWhiteSpace(app))
                return Error("请将 KAILONG_GSAS 设为 GSAS-II 的 App 目录。详见 docs 中的用户操作手册。");
            app = Path.GetFullPath(app.Trim().Trim('"'));
            string exe = Path.Combine(app, "pythonw.exe");
            string src = Path.Combine(root, "src");
            string script = Path.Combine(src, "kailong.py");

            if (!File.Exists(script))
                return Error("程序文件不完整。请将整个压缩包解压后，在同一目录保留 Kailong.exe 和 src 目录。");
            if (!File.Exists(exe) || !File.Exists(Path.Combine(app, "python.exe")))
                return Error("未找到 GSAS-II 的 Python 环境。\n\n" + app +
                    "\n\n请将 KAILONG_GSAS 设为含 python.exe 和 pythonw.exe 的 GSAS-II App 目录。");

            var line = new StringBuilder("-B -X utf8 ");
            line.Append(Quote(script));
            foreach (string arg in args) line.Append(' ').Append(Quote(arg));

            var start = new ProcessStartInfo(exe, line.ToString());
            start.WorkingDirectory = Environment.CurrentDirectory;
            start.UseShellExecute = false;
            start.CreateNoWindow = true;
            var env = start.EnvironmentVariables;
            env.Remove("PYTHONHOME");
            env["PYTHONPATH"] = src;
            env["KAILONG_GSAS"] = app;
            env["PYTHONUTF8"] = env["PYTHONNOUSERSITE"] = "1";
            env["OPENBLAS_NUM_THREADS"] = env["OMP_NUM_THREADS"] = env["MKL_NUM_THREADS"] = "1";
            env["PATH"] = String.Join(";", new [] {
                Path.Combine(app, "Library", "bin"), app,
                Path.Combine(app, "DLLs"), Path.Combine(app, "Scripts"), env["PATH"]
            });

            using (Process window = Process.Start(start))
            {
                if (window == null) return Error("无法启动 kailong。请在同一目录运行 kailong.cmd 查看详细信息。");
                if (window.WaitForExit(3000) && window.ExitCode != 0)
                    return Error("kailong 启动失败（退出码 " + window.ExitCode +
                        "）。请在同一目录运行 kailong.cmd 查看详细信息。");
            }
            return 0;
        }
        catch (Exception e)
        {
            return Error("kailong 启动失败。\n\n" + e.Message +
                "\n\n请确认安装路径及文件权限，或运行同目录的 kailong.cmd 查看详细信息。");
        }
    }
}
