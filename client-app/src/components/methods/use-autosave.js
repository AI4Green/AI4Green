import { describeWorkupError } from "components/workups/errors";
import { useCallback, useEffect, useRef, useState } from "react";

// how long to wait after the last change before saving
export const AUTOSAVE_DELAY_MS = 800;

/**
 * Saves a form shortly after the user stops changing it, as the workup steps
 * do. Call `markDirty` whenever the user changes a value; changes that come
 * from the server (e.g. the first render) aren't saved back.
 * @param {*} values The form's values. A new value after `markDirty` starts
 *   the countdown to a save.
 * @param {(values: *) => Promise<void>} save Saves the values.
 * @param {boolean} enabled Whether the user may save (false when read-only).
 * @returns {{ status: "idle" | "saving" | "saved" | "error", error: string | null, markDirty: () => void }}
 */
export const useAutosave = (values, save, enabled) => {
  const [status, setStatus] = useState("idle");
  const [error, setError] = useState(null);
  const isDirty = useRef(false);
  // the latest save function, so a change to it doesn't restart the countdown
  const saveRef = useRef(save);

  useEffect(() => {
    saveRef.current = save;
  }, [save]);

  useEffect(() => {
    if (!isDirty.current || !enabled) return undefined;

    const timeout = setTimeout(async () => {
      setStatus("saving");
      try {
        await saveRef.current(values);
        isDirty.current = false;
        setStatus("saved");
        setError(null);
      } catch (e) {
        console.error(e);
        setStatus("error");
        setError(await describeWorkupError(e));
      }
    }, AUTOSAVE_DELAY_MS);

    return () => clearTimeout(timeout);
  }, [values, enabled]);

  const markDirty = useCallback(() => {
    isDirty.current = true;
  }, []);

  return { status, error, markDirty };
};
