//! Bounded IndexedDB compare-and-swap. Only transaction completion means saved.
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use web_sys::{Event, EventTarget, IdbDatabase, IdbRequest, IdbTransaction, IdbTransactionMode};

pub(super) const MAX_ROWS: usize = 64;
pub(super) const MAX_BYTES: usize = 64 << 20;
const STORE: &str = "records";

pub(super) struct Entry {
    pub key: String,
    pub bytes: Vec<u8>,
}
struct Listener {
    target: EventTarget,
    name: &'static str,
    callback: Closure<dyn Fn(Event)>,
}
impl Listener {
    fn new(
        target: &EventTarget,
        name: &'static str,
        action: impl Fn(Event) + 'static,
    ) -> Result<Self, String> {
        let callback = Closure::<dyn Fn(Event)>::new(action);
        target
            .add_event_listener_with_callback(name, callback.as_ref().unchecked_ref())
            .map_err(|_| "Cannot observe pending-save database")?;
        Ok(Self {
            target: target.clone(),
            name,
            callback,
        })
    }
}
impl Drop for Listener {
    fn drop(&mut self) {
        let _ = self
            .target
            .remove_event_listener_with_callback(self.name, self.callback.as_ref().unchecked_ref());
    }
}
async fn request(request: &IdbRequest) -> Result<JsValue, String> {
    let (sender, receiver) = futures_channel::oneshot::channel();
    let sender = Rc::new(RefCell::new(Some(sender)));
    let success = {
        let sender = sender.clone();
        let request = request.clone();
        Listener::new(request.clone().unchecked_ref(), "success", move |_| {
            if let Some(sender) = sender.borrow_mut().take() {
                let _ = sender.send(
                    request
                        .result()
                        .map_err(|_| "Pending-save read failed".to_owned()),
                );
            }
        })?
    };
    let error = {
        let sender = sender.clone();
        Listener::new(request.unchecked_ref(), "error", move |_| {
            if let Some(sender) = sender.borrow_mut().take() {
                let _ = sender.send(Err("Pending-save read failed".into()));
            }
        })?
    };
    let result = receiver
        .await
        .map_err(|_| "Pending-save read interrupted".to_owned())?;
    drop((success, error));
    result
}
struct Completion {
    transaction: IdbTransaction,
    _complete: Listener,
    _abort: Listener,
    finished: Rc<Cell<bool>>,
    receiver: futures_channel::oneshot::Receiver<Result<(), String>>,
}
impl Completion {
    fn new(transaction: &IdbTransaction) -> Result<Self, String> {
        let (sender, receiver) = futures_channel::oneshot::channel();
        let sender = Rc::new(RefCell::new(Some(sender)));
        let finished = Rc::new(Cell::new(false));
        let complete = {
            let sender = sender.clone();
            let finished = finished.clone();
            Listener::new(transaction.unchecked_ref(), "complete", move |_| {
                finished.set(true);
                if let Some(sender) = sender.borrow_mut().take() {
                    let _ = sender.send(Ok(()));
                }
            })?
        };
        let abort = {
            let sender = sender.clone();
            let finished = finished.clone();
            Listener::new(transaction.unchecked_ref(), "abort", move |_| {
                finished.set(true);
                if let Some(sender) = sender.borrow_mut().take() {
                    let _ =
                        sender.send(Err("Could not preserve pending save in this browser".into()));
                }
            })?
        };
        Ok(Self {
            transaction: transaction.clone(),
            _complete: complete,
            _abort: abort,
            finished,
            receiver,
        })
    }
    async fn committed(mut self) -> Result<(), String> {
        (&mut self.receiver)
            .await
            .map_err(|_| "Pending-save transaction interrupted".to_owned())?
    }
}
impl Drop for Completion {
    fn drop(&mut self) {
        if !self.finished.get() {
            let _ = self.transaction.abort();
        }
    }
}
pub(super) async fn open() -> Result<IdbDatabase, String> {
    let factory = web_sys::window()
        .ok_or("No browser window")?
        .indexed_db()
        .map_err(|_| "IndexedDB is unavailable")?
        .ok_or("IndexedDB is unavailable")?;
    let pending = factory
        .open_with_u32("collagene-pending-saves", 1)
        .map_err(|_| "Cannot open pending-save database")?;
    let upgrade = {
        let observed = pending.clone();
        Listener::new(pending.unchecked_ref(), "upgradeneeded", move |_| {
            if let Ok(db) = observed
                .result()
                .and_then(|value| value.dyn_into::<IdbDatabase>())
            {
                let _ = db.create_object_store(STORE);
            }
        })?
    };
    let value = request(pending.unchecked_ref()).await?;
    drop(upgrade);
    value
        .dyn_into::<IdbDatabase>()
        .map_err(|_| "Unsupported pending-save database".into())
}
fn entries(value: JsValue) -> Result<Vec<Entry>, String> {
    if !js_sys::Array::is_array(&value) {
        return Err("Invalid pending-save index".into());
    }
    let values = js_sys::Array::from(&value);
    if values.length() as usize > MAX_ROWS {
        return Err("Pending-save queue exceeds 64 records".into());
    }
    let mut total = 0usize;
    let mut seen = std::collections::BTreeSet::new();
    let mut result = Vec::new();
    for value in values.iter() {
        if !js_sys::Array::is_array(&value) {
            return Err("Invalid pending-save record".into());
        }
        let entry = js_sys::Array::from(&value);
        let key = entry.get(0).as_string().ok_or("Invalid pending-save key")?;
        if entry.length() != 2 || key.len() > 256 || !seen.insert(key.clone()) {
            return Err("Invalid pending-save record key".into());
        }
        let bytes = entry
            .get(1)
            .dyn_into::<js_sys::Uint8Array>()
            .map_err(|_| "Pending save is not binary data")?;
        total = total
            .checked_add(bytes.length() as usize)
            .ok_or("Pending saves exceed 64 MiB")?;
        if total > MAX_BYTES {
            return Err("Pending saves exceed 64 MiB".into());
        }
        result.push(Entry {
            key,
            bytes: bytes.to_vec(),
        });
    }
    Ok(result)
}
pub(super) async fn list(db: &IdbDatabase) -> Result<Vec<Entry>, String> {
    let tx = db
        .transaction_with_str(STORE)
        .map_err(|_| "Cannot read pending saves")?;
    let completion = Completion::new(&tx)?;
    let pending = tx
        .object_store(STORE)
        .map_err(|_| "Cannot read pending-save store")?
        .get_all_with_key_and_limit(&JsValue::UNDEFINED, MAX_ROWS as u32 + 1)
        .map_err(|_| "Cannot list pending saves")?;
    let result = entries(request(&pending).await?)?;
    completion.committed().await?;
    Ok(result)
}
pub(super) async fn compare_exchange(
    db: &IdbDatabase,
    key: &str,
    expected: Option<&[u8]>,
    replacement: Option<&[u8]>,
) -> Result<bool, String> {
    if replacement.is_some_and(|bytes| bytes.len() > MAX_BYTES) {
        return Err("Pending saves exceed 64 MiB".into());
    }
    let tx = db
        .transaction_with_str_and_mode(STORE, IdbTransactionMode::Readwrite)
        .map_err(|_| "Cannot preserve pending save")?;
    let completion = Completion::new(&tx)?;
    let store = tx
        .object_store(STORE)
        .map_err(|_| "Cannot open pending-save store")?;
    let pending = store
        .get_all_with_key_and_limit(&JsValue::UNDEFINED, MAX_ROWS as u32 + 1)
        .map_err(|_| "Cannot inspect pending saves")?;
    let failure = Rc::new(RefCell::new(None::<String>));
    let swapped = Rc::new(Cell::new(false));
    let listener = {
        let pending = pending.clone();
        let tx = tx.clone();
        let failure = failure.clone();
        let swapped = swapped.clone();
        let key = key.to_owned();
        let expected = expected.map(ToOwned::to_owned);
        let replacement = replacement.map(ToOwned::to_owned);
        Listener::new(pending.clone().unchecked_ref(), "success", move |_| {
            let result = (|| {
                let values = entries(
                    pending
                        .result()
                        .map_err(|_| "Cannot inspect pending saves")?,
                )?;
                let current = values.iter().find(|value| value.key == key);
                if current.map(|entry| entry.bytes.as_slice()) != expected.as_deref() {
                    return Ok(());
                }
                if let Some(replacement) = &replacement {
                    let total = values
                        .iter()
                        .filter(|value| value.key != key)
                        .map(|value| value.bytes.len())
                        .sum::<usize>();
                    if total
                        .checked_add(replacement.len())
                        .is_none_or(|total| total > MAX_BYTES)
                        || (current.is_none() && values.len() >= MAX_ROWS)
                    {
                        return Err(
                            "Pending saves exceed their 64-record / 64-MiB limit".to_owned()
                        );
                    }
                    let value = js_sys::Array::of2(
                        &JsValue::from_str(&key),
                        &js_sys::Uint8Array::from(replacement.as_slice()),
                    );
                    store
                        .put_with_key(&value, &JsValue::from_str(&key))
                        .map_err(|_| "Cannot write pending save")?;
                } else {
                    store
                        .delete(&JsValue::from_str(&key))
                        .map_err(|_| "Cannot acknowledge pending save")?;
                }
                swapped.set(true);
                Ok::<_, String>(())
            })();
            if let Err(error) = result {
                *failure.borrow_mut() = Some(error);
                let _ = tx.abort();
            }
        })?
    };
    let committed = completion.committed().await;
    drop(listener);
    let error = failure.borrow_mut().take();
    if let Some(error) = error {
        return Err(error);
    }
    committed?;
    Ok(swapped.get())
}
