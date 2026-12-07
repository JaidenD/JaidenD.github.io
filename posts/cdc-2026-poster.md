---
title: My CDC 2026 Poster
date: 2026-12-07
summary: This is a poster for my SO(3) path following paper, accepted to IEEE CDC 2026. The format was a digital display, so I took advantage of the medium by making an HTML-based poster with animations.
---

This is a poster for my SO(3) path following paper, accepted to IEEE CDC 2026. The format was a digital display, so I took advantage of the medium by making an HTML-based poster with animations.

<div class="cdc-poster" id="cdc-poster">
  <iframe src="posts/cdc-2026-poster/poster.html" allow="fullscreen" title="Live poster: Attitude Path Following for Rigid Bodies Using Normal Tubular Coordinates"></iframe>
</div>

<p class="cdc-poster-actions">
  <button type="button" id="cdc-poster-fullscreen">View full screen</button>
  <a href="cdc-2026-poster/poster.html" target="_blank" rel="noopener">Open in a new tab</a>
</p>

<style>
  /* The poster is a 1920 x 1080 board. On wide screens it is shown at full size and scaled
     down to the column; on phones it gets a tall frame and stacks into one column. */
  .cdc-poster { position: relative; width: 100%; aspect-ratio: 16 / 9; overflow: hidden;
    margin: 1.6em 0 0.6em; border: 1px solid var(--line, #e4e3ec); background: #fff; }
  .cdc-poster iframe { position: absolute; left: 0; top: 0; width: 1920px; height: 1080px;
    border: 0; transform-origin: 0 0; }
  .cdc-poster.narrow { aspect-ratio: auto; height: 80vh; }
  .cdc-poster.narrow iframe { width: 100%; height: 100%; transform: none !important; }
  .cdc-poster-actions { display: flex; flex-wrap: wrap; gap: 0.4em 1.4em;
    font-family: var(--mono, monospace); font-size: 0.9rem; }
  .cdc-poster-actions button { font: inherit; color: var(--link, #2a5db0); background: none;
    border: 0; padding: 0; cursor: pointer; text-decoration: underline; }
</style>

<script>
(function () {
  var box = document.getElementById('cdc-poster');
  var frame = box.querySelector('iframe');
  function fit() {
    var w = box.clientWidth;
    box.classList.toggle('narrow', w < 560);
    frame.style.transform = w < 560 ? '' : 'scale(' + (w / 1920) + ')';
  }
  fit();
  if (window.ResizeObserver) new ResizeObserver(fit).observe(box);
  else window.addEventListener('resize', fit);

  document.getElementById('cdc-poster-fullscreen').addEventListener('click', function () {
    var request = frame.requestFullscreen || frame.webkitRequestFullscreen;
    var fallback = function () { window.location.href = 'posts/cdc-2026-poster/poster.html'; };
    if (!request) return fallback();
    frame.style.transform = '';
    Promise.resolve(request.call(frame)).then(function () { frame.contentWindow.focus(); }, function () { fit(); fallback(); });
  });
  document.addEventListener('fullscreenchange', function () { if (!document.fullscreenElement) fit(); });
})();
</script>
