.pragma library

// The recent-file list as it is stored in the settings: a JSON array of file URLs, newest first.
const LIMIT = 5

function parse(stored) {
    if (!stored) return []
    try {
        const list = JSON.parse(stored)
        return Array.isArray(list) ? list.filter(f => typeof f === "string" && f !== "").slice(0, LIMIT) : []
    } catch (e) {
        return []
    }
}

// "|" and "%7C" mean the same in a URL; one spelling keeps a file from being listed twice.
function key(file) { return file.replace(/\|/g, "%7C") }

function add(stored, file) {
    if (!file) return JSON.stringify(parse(stored))
    return JSON.stringify([key(file)].concat(parse(stored).filter(f => f !== key(file))).slice(0, LIMIT))
}

function remove(stored, file) {
    return JSON.stringify(parse(stored).filter(f => f !== key(file)))
}

// Versions up to December 2026 joined the entries with "|".
function fromJoined(joined) {
    return JSON.stringify(joined ? joined.split("|").filter(f => f !== "").slice(0, LIMIT) : [])
}

function displayName(file) {
    const name = file.substring(file.lastIndexOf("/") + 1) || file
    try { return decodeURIComponent(name) } catch (e) { return name }
}
