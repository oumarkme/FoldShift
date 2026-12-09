# Windows only. Choose two real files from disk in the page's file boxes (as a person does), press Compare, and fail
# unless the comparison finishes with its figures. Files picked from disk differ from the in-memory files of
# selftest.js: WebView2 sends them to the app's URL scheme without their content unless the page reads them first.
# Drives the real WebView2 window through its remote-debugging port (Chrome DevTools Protocol).
# Usage: powershell -File disk_upload.ps1 <FoldShift.exe> <reference file> <case file> <work folder>
param([string]$Exe, [string]$Ref, [string]$Case, [string]$Work)
$ErrorActionPreference = "Stop"
$env:PSPLOT_HOME = "$Work\home"
$env:WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS = "--remote-debugging-port=9333"
# a WebView2 folder of its own: a browser process still closing from an earlier start of the app (the self-test)
# would otherwise take this window over, without the debugging port
$env:WEBVIEW2_USER_DATA_FOLDER = "$Work\webview2"
Remove-Item Env:FOLDSHIFT_SELFTEST -ErrorAction SilentlyContinue
$p = Start-Process -FilePath $Exe -PassThru -RedirectStandardOutput "$Work\out.txt" -RedirectStandardError "$Work\err.txt"
try {
  $page = $null
  $seen = "nothing"
  for ($i = 0; $i -lt 120 -and -not $page; $i++) {
    Start-Sleep -Milliseconds 500
    try {
      $list = Invoke-RestMethod "http://127.0.0.1:9333/json" -TimeoutSec 2
      $seen = ($list | ForEach-Object { $_.url }) -join ", "
      $page = $list | Where-Object { $_.url -like "*foldshift*" } | Select-Object -First 1
    } catch {}
  }
  if (-not $page) {
    "App still running: " + -not $p.HasExited
    Get-Content "$Work\err.txt" -ErrorAction SilentlyContinue
    throw "no page on the debugging port (pages seen: $seen)"
  }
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
  Start-Sleep -Milliseconds 500
  "Compare enabled: " + (Js "!document.querySelector('#goCmp').disabled")
  [void](Js "document.querySelector('#goCmp').click()")
  $state = ""
  for ($i = 0; $i -lt 120; $i++) {
    Start-Sleep -Milliseconds 500
    $state = Js "(()=>{const e=document.querySelector('#cmpErr').textContent;const r=!document.querySelector('#nav [data-n=\'3\']').disabled&&document.querySelector('#goCmp').textContent==='Compare';return e?'ERROR: '+e:(r?'DONE':'')})()"
    if ($state) { break }
  }
  "Result: $state"
  "Figures: " + (Js "[...document.querySelectorAll('.figs img')].map(i=>i.naturalWidth).join(',')")
  $ws.Dispose()
  if ($state -ne "DONE") { throw "comparison of files from disk failed: $state" }
} finally {
  Stop-Process -Id $p.Id -Force -ErrorAction SilentlyContinue
}
