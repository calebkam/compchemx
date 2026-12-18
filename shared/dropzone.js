/* Drag-and-drop file import. CCXDrop.attach(fn) calls fn(file, text) for each dropped text file. */
(function () {
  function attach(handler, label) {
    var ov = document.createElement('div');
    ov.setAttribute('aria-hidden', 'true');
    ov.style.cssText = 'position:fixed;inset:0;z-index:99999;display:none;align-items:center;justify-content:center;pointer-events:none;background:rgba(0,0,0,.45)';
    var box = document.createElement('div');
    box.style.cssText = 'border:2px dashed var(--accent,#d97757);border-radius:14px;padding:28px 40px;font:600 18px system-ui,sans-serif;color:var(--fg,#fff);background:var(--panel,#222);';
    box.textContent = label || 'Drop a file to import';
    ov.appendChild(box); document.addEventListener('DOMContentLoaded', function () { document.body.appendChild(ov); });
    if (document.body) document.body.appendChild(ov);
    var depth = 0;
    function hasFiles(e) { var t = e.dataTransfer && e.dataTransfer.types; return !!t && Array.prototype.indexOf.call(t, 'Files') >= 0; }
    window.addEventListener('dragenter', function (e) { if (!hasFiles(e)) return; e.preventDefault(); depth++; ov.style.display = 'flex'; });
    window.addEventListener('dragover', function (e) { if (!hasFiles(e)) return; e.preventDefault(); e.dataTransfer.dropEffect = 'copy'; });
    window.addEventListener('dragleave', function (e) { if (!hasFiles(e)) return; depth = Math.max(0, depth - 1); if (!depth) ov.style.display = 'none'; });
    window.addEventListener('drop', function (e) {
      if (!hasFiles(e)) return; e.preventDefault(); depth = 0; ov.style.display = 'none';
      Array.prototype.slice.call(e.dataTransfer.files).forEach(function (f) {
        var r = new FileReader(); r.onload = function () { try { handler(f, String(r.result)); } catch (err) { console.error(err); } }; r.readAsText(f);
      });
    });
  }
  window.CCXDrop = { attach: attach };
})();
