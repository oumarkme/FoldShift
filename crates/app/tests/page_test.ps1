# Windows page test of the built app in a real browser (Microsoft Edge, headless): starts FoldShift.exe, opens its
# page, chooses two files from disk in the file boxes (as a person does), runs page_test.js in the page, then closes
# the page and checks that the app quits and removes its session folder. Driven through the Chrome DevTools Protocol.
# Usage: powershell -File page_test.ps1 <FoldShift.exe> <reference file> <case file> <empty work folder>
param([string]$Exe, [string]$Ref, [string]$Case, [string]$Work)
$ErrorActionPreference = "Stop"
$edge = @("${env:ProgramFiles(x86)}\Microsoft\Edge\Application\msedge.exe", "$env:ProgramFiles\Microsoft\Edge\Application\msedge.exe") |
  Where-Object { Test-Path $_ } | Select-Object -First 1
if (-not $edge) { throw "Microsoft Edge not found" }
$port = 8790; $dbg = 9335
$env:PSPLOT_HOME = "$Work\home"
$app = Start-Process -FilePath $Exe -ArgumentList "--no-browser", "--port", $port -PassThru `
  -RedirectStandardOutput "$Work\app_out.txt" -RedirectStandardError "$Work\app_err.txt"
$br = Start-Process -FilePath $edge -PassThru -ArgumentList "--headless=new", "--remote-debugging-port=$dbg",
  "--user-data-dir=$Work\edge", "--no-first-run", "http://127.0.0.1:$port/" `
  -RedirectStandardOutput "$Work\edge_out.txt" -RedirectStandardError "$Work\edge_err.txt"
try {
  $page = $null
  for ($i = 0; $i -lt 60 -and -not $page; $i++) {
    Start-Sleep -Milliseconds 500
    try { $page = (Invoke-RestMethod "http://127.0.0.1:$dbg/json" -TimeoutSec 2) | Where-Object { $_.url -like "*127.0.0.1:$port*" } | Select-Object -First 1 } catch {}
  }
  if (-not $page) { throw "the page did not open in Edge" }
  "page open: $($page.url)"
  $ws = New-Object System.Net.WebSockets.ClientWebSocket
  $ws.ConnectAsync([Uri]$page.webSocketDebuggerUrl, [Threading.CancellationToken]::None).Wait()
  $script:n = 0
  function Cdp($method, $params) {
    $script:n++
    $msg = @{ id = $script:n; method = $method; params = $params } | ConvertTo-Json -Depth 10 -Compress
    $b = [Text.Encoding]::UTF8.GetBytes($msg)
    $ws.SendAsync([ArraySegment[byte]]$b, "Text", $true, [Threading.CancellationToken]::None).Wait()
    while ($true) {
      $buf = New-Object byte[] 1048576; $sb = New-Object Text.StringBuilder
      do { $r = $ws.ReceiveAsync([ArraySegment[byte]]$buf, [Threading.CancellationToken]::None); $r.Wait()
           [void]$sb.Append([Text.Encoding]::UTF8.GetString($buf, 0, $r.Result.Count)) } while (-not $r.Result.EndOfMessage)
      $j = $sb.ToString() | ConvertFrom-Json
      if ($j.id -eq $script:n) { return $j }
    }
  }
  function Js($expr) { (Cdp "Runtime.evaluate" @{ expression = $expr; returnByValue = $true; awaitPromise = $true }).result.result.value }
  for ($i = 0; $i -lt 40 -and -not (Js "!!document.querySelector('#rz')"); $i++) { Start-Sleep -Milliseconds 250 }
  $doc = (Cdp "DOM.getDocument" @{ depth = 0 }).result.root.nodeId
  foreach ($pair in @(@("#rz", (Resolve-Path $Ref).Path), @("#cz", (Resolve-Path $Case).Path))) {
    $node = (Cdp "DOM.querySelector" @{ nodeId = $doc; selector = $pair[0] }).result.nodeId
    [void](Cdp "DOM.setFileInputFiles" @{ nodeId = $node; files = @($pair[1]) })
  }
  "files chosen; running page_test.js"
  # a plain string: Get-Content would add properties that ConvertTo-Json follows without end
  [void](Cdp "Runtime.evaluate" @{ expression = [IO.File]::ReadAllText("$PSScriptRoot\page_test.js") })
  $out = ""
  for ($i = 0; $i -lt 300 -and -not $out; $i++) { Start-Sleep 1; $out = Js "window.__pageTest" }
  if (-not $out) { throw "page_test.js did not finish within 5 minutes" }
  $report = $out | ConvertFrom-Json
  $report.checks | ForEach-Object { "{0,-6} {1}  {2}" -f $(if ($_.ok) { "ok" } else { "FAIL" }), $_.name, $_.detail }
  # a request from another site is refused
  $code = try { (Invoke-WebRequest "http://127.0.0.1:$port/api/history" -Headers @{ Origin = "http://example.com" } -UseBasicParsing).StatusCode } catch { [int]$_.Exception.Response.StatusCode }
  $foreign = $code -eq 403
  "{0,-6} {1}  {2}" -f $(if ($foreign) { "ok" } else { "FAIL" }), "request from another site refused", "HTTP $code"
  # closing the page sends a goodbye; the app must quit within 5 s plus its check interval, and remove its runs
  [void](Cdp "Page.close" @{})
  $ws.Dispose()
  $quit = $app.WaitForExit(15000)
  $left = @(Get-ChildItem "$Work\home\runs" -Directory -ErrorAction SilentlyContinue).Count
  "{0,-6} {1}  {2}" -f $(if ($quit -and $left -eq 0) { "ok" } else { "FAIL" }), "app quits when the page closes", "quit $quit, session folders left $left"
  if (-not $report.ok -or -not $foreign -or -not $quit -or $left -ne 0) { throw "page test failed" }
  "PAGE TEST PASSED ($($report.userAgent))"
} finally {
  Stop-Process -Id $br.Id -Force -ErrorAction SilentlyContinue
  Stop-Process -Id $app.Id -Force -ErrorAction SilentlyContinue
}
