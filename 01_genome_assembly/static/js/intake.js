/* Data intake: archive search and resumable chunked upload.
 *
 * The uploader slices the file in the browser and sends raw chunk bodies with a
 * small number of requests in flight at once. The server seeks to each chunk's
 * offset in a pre-allocated file, so there is no reassembly pass at the end and
 * an interrupted transfer resumes from the chunks that already landed.
 */

const CHUNK_SIZE = 32 * 1024 * 1024;   // 32 MB per chunk
const CONCURRENCY = 4;                 // chunks in flight at once

function humanSize(bytes) {
    if (!bytes) return '0 B';
    const units = ['B', 'KB', 'MB', 'GB', 'TB'];
    let value = bytes, i = 0;
    while (value >= 1024 && i < units.length - 1) { value /= 1024; i++; }
    return (i === 0 ? value : value.toFixed(1)) + ' ' + units[i];
}

function copyText(elementId, button) {
    const text = document.getElementById(elementId).textContent;
    navigator.clipboard.writeText(text).then(() => {
        const original = button.textContent;
        button.textContent = 'Copied';
        setTimeout(() => { button.textContent = original; }, 1500);
    });
}

/* ============================================================
 *  Archive search
 * ============================================================ */

const runQuery = document.getElementById('run-query');
const runSearchBtn = document.getElementById('run-search-btn');
const runResults = document.getElementById('run-results');
const runForm = document.getElementById('run-form');

if (runSearchBtn) {
    runSearchBtn.addEventListener('click', searchRuns);
    runQuery.addEventListener('keydown', (e) => {
        if (e.key === 'Enter') { e.preventDefault(); searchRuns(); }
    });
}

async function searchRuns() {
    const term = runQuery.value.trim();
    if (!term) return;
    runResults.innerHTML = '<p class="muted"><i class="fa-solid fa-spinner fa-spin"></i> Searching the ENA portal…</p>';
    runForm.style.display = 'none';

    let payload;
    try {
        const resp = await fetch('/api/search/runs?q=' + encodeURIComponent(term) + '&limit=50');
        payload = await resp.json();
    } catch (err) {
        runResults.innerHTML = '<div class="flash flash-err">Search failed: ' + err + '</div>';
        return;
    }
    if (payload.error) {
        runResults.innerHTML = '<div class="flash flash-err">' + payload.error + '</div>';
        return;
    }
    const runs = payload.runs || [];
    if (!runs.length) {
        runResults.innerHTML = '<p class="muted">No runs matched that query.</p>';
        return;
    }

    let html = '<table class="compact"><thead><tr>' +
        '<th></th><th>Run</th><th>Organism</th><th>Platform</th><th>Layout</th>' +
        '<th>Strategy</th><th>Reads</th><th>Size</th><th>Suggested type</th>' +
        '</tr></thead><tbody>';
    for (const run of runs) {
        html += '<tr>' +
            '<td><input type="checkbox" class="run-pick" value="' + run.run_accession + '"></td>' +
            '<td class="mono">' + run.run_accession + '</td>' +
            '<td><em>' + (run.scientific_name || '-') + '</em></td>' +
            '<td>' + (run.instrument_platform || '-') + '<br><small class="muted">' +
                (run.instrument_model || '') + '</small></td>' +
            '<td>' + (run.library_layout || '-') + '</td>' +
            '<td>' + (run.library_strategy || '-') + '</td>' +
            '<td class="nowrap">' + (run.read_count ? Number(run.read_count).toLocaleString() : '-') + '</td>' +
            '<td class="nowrap">' + (run.total_human || '-') + '</td>' +
            '<td><span class="route-badge">' + (run.suggested_type || '-') + '</span></td>' +
            '</tr>';
    }
    html += '</tbody></table>';
    runResults.innerHTML = html;
    runForm.style.display = 'block';

    runForm.addEventListener('submit', () => {
        const picked = Array.from(document.querySelectorAll('.run-pick:checked'))
                            .map(cb => cb.value);
        document.getElementById('run-accessions').value = picked.join(',');
        document.getElementById('run-method-field').value =
            document.getElementById('run-method').value;
    }, { once: true });
}

/* ============================================================
 *  Chunked upload
 * ============================================================ */

const uploadInput = document.getElementById('upload-input');
const uploadAdvice = document.getElementById('upload-advice');
const uploadList = document.getElementById('upload-list');
const uploadStart = document.getElementById('upload-start');
let queued = [];

if (uploadInput) {
    uploadInput.addEventListener('change', () => {
        queued = Array.from(uploadInput.files);
        renderAdvice();
        renderQueue();
        uploadStart.style.display = queued.length ? 'inline-block' : 'none';
    });
    uploadStart.addEventListener('click', startUploads);
}

/* The whole point of this: the browser knows the file size the moment it is
 * picked, so the user hears about the better transfer lane before a single
 * byte moves rather than forty minutes into a doomed upload. */
function renderAdvice() {
    if (!queued.length) { uploadAdvice.innerHTML = ''; return; }
    const total = queued.reduce((sum, f) => sum + f.size, 0);
    const biggest = Math.max(...queued.map(f => f.size));

    if (biggest > CHUNKED_UPLOAD_MAX) {
        uploadAdvice.innerHTML =
            '<div class="flash flash-err" style="flex-direction:column; align-items:flex-start;">' +
            '<div><i class="fa-solid fa-triangle-exclamation"></i> <strong>Do not upload this through the browser.</strong></div>' +
            '<div style="font-size:.86rem; margin-top:.4rem;">' +
            'The largest file is ' + humanSize(biggest) + '. Over ' + humanSize(CHUNKED_UPLOAD_MAX) +
            ' the browser is the bottleneck and a single interruption costs you hours. Use one of these instead:' +
            '<ul style="margin:.5rem 0 0 1rem;">' +
            '<li><strong>Already on the server?</strong> Register the path in lane 1 — instant, nothing is copied.</li>' +
            '<li><strong>Public data?</strong> Search for the accession in lane 2 — the server downloads it directly.</li>' +
            '<li><strong>On another machine?</strong> rsync it into the drop-box (lane 4), then claim it here:</li>' +
            '</ul>' +
            '<div class="copy-box" style="margin-top:.6rem;">' +
            '<code id="rsync-advice">' + RSYNC_TEMPLATE + '</code>' +
            '<button type="button" onclick="copyText(\'rsync-advice\', this)">Copy</button></div>' +
            '</div></div>';
    } else if (biggest > SIMPLE_UPLOAD_MAX) {
        uploadAdvice.innerHTML =
            '<div class="flash flash-warn">' +
            '<i class="fa-solid fa-clock"></i> <span>' +
            humanSize(total) + ' queued. This will take a while — the transfer is chunked and ' +
            'resumable, so you can close the tab and pick it up later. If the file already ' +
            'exists on the server, registering its path (lane 1) is instant instead.</span></div>';
    } else {
        uploadAdvice.innerHTML =
            '<div class="flash flash-ok"><i class="fa-solid fa-circle-check"></i> ' +
            humanSize(total) + ' queued — small enough to upload directly.</div>';
    }
}

function renderQueue() {
    uploadList.innerHTML = queued.map((f, i) =>
        '<div class="upload-item" id="up-' + i + '">' +
        '<div class="upload-name"><span class="mono">' + f.name + '</span>' +
        '<span class="muted" id="up-status-' + i + '">' + humanSize(f.size) + '</span></div>' +
        '<progress id="up-bar-' + i + '" value="0" max="100"></progress></div>'
    ).join('');
}

async function startUploads() {
    uploadStart.disabled = true;
    for (let i = 0; i < queued.length; i++) {
        try {
            await uploadOne(queued[i], i);
        } catch (err) {
            document.getElementById('up-status-' + i).innerHTML =
                '<span style="color:var(--err)">failed: ' + err.message + '</span>';
        }
    }
    uploadStart.disabled = false;
    setTimeout(() => window.location.reload(), 1200);
}

async function uploadOne(file, slot) {
    const statusEl = document.getElementById('up-status-' + slot);
    const barEl = document.getElementById('up-bar-' + slot);
    statusEl.textContent = 'preparing…';

    const initResp = await fetch('/project/' + PROJECT_ID + '/upload/init', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ filename: file.name, size: file.size, chunk_size: CHUNK_SIZE })
    });
    const init = await initResp.json();
    if (!initResp.ok) throw new Error(init.error || 'could not start');

    const totalChunks = Math.ceil(file.size / CHUNK_SIZE);
    const done = new Set(init.received || []);
    if (init.resumed && done.size) {
        statusEl.textContent = 'resuming (' + done.size + '/' + totalChunks + ' chunks already sent)';
    }

    let next = 0;
    let completed = done.size;
    const startedAt = Date.now();

    async function worker() {
        while (true) {
            let index;
            // Claim the next chunk that has not been sent yet.
            do { index = next++; } while (index < totalChunks && done.has(index));
            if (index >= totalChunks) return;

            const slice = file.slice(index * CHUNK_SIZE,
                                     Math.min((index + 1) * CHUNK_SIZE, file.size));
            let attempt = 0;
            while (true) {
                try {
                    const resp = await fetch(
                        '/project/' + PROJECT_ID + '/upload/chunk?upload_id=' +
                        encodeURIComponent(init.upload_id) + '&index=' + index,
                        { method: 'PUT', body: slice });
                    if (!resp.ok) throw new Error('chunk ' + index + ' rejected');
                    break;
                } catch (err) {
                    // A dropped chunk is cheap to retry; only give up after three tries.
                    if (++attempt >= 3) throw err;
                    await new Promise(r => setTimeout(r, 1000 * attempt));
                }
            }

            completed++;
            const pct = (completed / totalChunks) * 100;
            barEl.value = pct;
            const elapsed = (Date.now() - startedAt) / 1000;
            const sent = (completed - done.size) * CHUNK_SIZE;
            const rate = elapsed > 0 ? sent / elapsed : 0;
            statusEl.textContent = pct.toFixed(1) + '% · ' + humanSize(rate) + '/s';
        }
    }

    await Promise.all(Array.from({ length: CONCURRENCY }, worker));

    const finishResp = await fetch('/project/' + PROJECT_ID + '/upload/finish', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ upload_id: init.upload_id })
    });
    const finish = await finishResp.json();
    if (!finishResp.ok) throw new Error(finish.error || 'could not finalise');

    barEl.value = 100;
    statusEl.innerHTML = '<span style="color:var(--ok)"><i class="fa-solid fa-check"></i> uploaded</span>';
}
